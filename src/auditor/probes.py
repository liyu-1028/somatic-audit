"""Layer 3a raw-FASTQ probing with competitive tie handling and reference homology guard."""
from __future__ import annotations

import gzip
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import pysam

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

VALID_PROBE_MODES = (
    "legacy_cli",
    "exact_only",
    "competitive_fuzzy",
    "repeat_mask_baseline",
    "guarded_competitive",
)

VALID_SEARCH_SCOPES = (
    "local_window",
    "panel_padded",
    "full_reference",
)


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def normalize_qname(header_line: str) -> str:
    tok = header_line.strip().split()[0]
    if tok.startswith("@"):
        tok = tok[1:]
    if len(tok) > 2 and tok[-2] == "/" and tok[-1] in ("1", "2"):
        tok = tok[:-2]
    return tok


def left_normalize(fa: pysam.FastaFile, chrom: str, pos1: int, ref: str, alt: str) -> tuple[str, int, str, str]:
    """Parsimonious VCF left-normalization preserving MNVs intact."""
    r = ref.upper()
    a = alt.upper()
    p = int(pos1)
    if r == a:
        return chrom, p, r, a
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r = r[:-1]
        a = a[:-1]
    while len(r) != len(a) and r[-1] == a[-1] and p > 1:
        p -= 1
        prev = fa.fetch(chrom, p - 1, p).upper()
        r = prev + r[:-1]
        a = prev + a[:-1]
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r = r[1:]
        a = a[1:]
        p += 1
    if len(r) == len(a):
        while len(r) > 1 and r[-1] == a[-1]:
            r = r[:-1]
            a = a[:-1]
    return chrom, p, r, a


def build_variant_probe(
    fa: pysam.FastaFile,
    *,
    event_id: str,
    chrom: str,
    pos1: int,
    ref: str,
    alt: str,
    flank: int = 12,
    repeat_ctx: bool = False,
) -> dict[str, Any]:
    """Construct normalized ref/alt haplotype probes with explicit left/right flanks."""
    nc, np1, nr, na = left_normalize(fa, chrom, pos1, ref, alt)
    p0 = np1 - 1
    chrom_len = fa.get_reference_length(nc)
    left = fa.fetch(nc, max(0, p0 - flank), p0).upper()
    right = fa.fetch(nc, min(chrom_len, p0 + len(nr)), min(chrom_len, p0 + len(nr) + flank)).upper()
    return {
        "event_id": event_id,
        "chrom": nc,
        "pos": np1,
        "ref": nr,
        "alt": na,
        "flank_requested": flank,
        "left_flank": left,
        "right_flank": right,
        "left_len": len(left),
        "right_len": len(right),
        "ref_probe": left + nr + right,
        "alt_probe": left + na + right,
        "alt_probe_len": len(left) + len(na) + len(right),
        "repeat_ctx": bool(repeat_ctx),
    }


def _best_flank_mm_on_strand(
    seq_u: str,
    left_flank: str,
    core: str,
    right_flank: str,
    max_flank_mm: int,
) -> int | None:
    clen = len(core)
    llen = len(left_flank)
    rlen = len(right_flank)
    best: int | None = None
    start = 0
    while True:
        idx = seq_u.find(core, start)
        if idx < 0:
            break
        start = idx + 1
        if idx < llen or idx + clen + rlen > len(seq_u):
            continue
        l_obs = seq_u[idx - llen : idx]
        r_obs = seq_u[idx + clen : idx + clen + rlen]
        mm = 0
        for a, b in zip(l_obs, left_flank):
            if a != b:
                mm += 1
                if mm > max_flank_mm:
                    break
        if mm <= max_flank_mm:
            for a, b in zip(r_obs, right_flank):
                if a != b:
                    mm += 1
                    if mm > max_flank_mm:
                        break
        if mm <= max_flank_mm and (best is None or mm < best):
            best = mm
            if best == 0:
                return 0
    return best


def best_flank_mismatches_bidirectional(
    read_seq: str,
    left_flank: str,
    core: str,
    right_flank: str,
    max_flank_mm: int,
) -> int | None:
    seq_u = read_seq.upper()
    m_fwd = _best_flank_mm_on_strand(seq_u, left_flank, core, right_flank, max_flank_mm)
    if m_fwd == 0:
        return 0
    seq_rc = revcomp(seq_u)
    m_rev = _best_flank_mm_on_strand(seq_rc, left_flank, core, right_flank, max_flank_mm)
    if m_fwd is None:
        return m_rev
    if m_rev is None:
        return m_fwd
    return min(m_fwd, m_rev)


def classify_read_competitive(
    read_seq: str,
    left_flank: str,
    ref_core: str,
    alt_core: str,
    right_flank: str,
    max_flank_mm: int = 2,
) -> tuple[str, int | None, int | None]:
    """Competitive core-exact, flank-tolerant classifier across both orientations.

    Returns (call, ref_best_mm, alt_best_mm) where call is one of:
      'ALT', 'REF', 'AMBIGUOUS', 'NO_HIT'.
    Ties (e.g. 0/0 or 1/1) strictly return 'AMBIGUOUS', never 'ALT'.
    """
    alt_best = best_flank_mismatches_bidirectional(read_seq, left_flank, alt_core, right_flank, max_flank_mm)
    ref_best = best_flank_mismatches_bidirectional(read_seq, left_flank, ref_core, right_flank, max_flank_mm)

    if alt_best is None and ref_best is None:
        return "NO_HIT", None, None
    if alt_best is not None and ref_best is None:
        return "ALT", None, alt_best
    if ref_best is not None and alt_best is None:
        return "REF", ref_best, None
    assert alt_best is not None and ref_best is not None
    if alt_best < ref_best:
        return "ALT", ref_best, alt_best
    if ref_best < alt_best:
        return "REF", ref_best, alt_best
    return "AMBIGUOUS", ref_best, alt_best


def classify_read_legacy_cli(
    read_seq: str,
    probe: dict[str, Any],
    max_flank_mm: int = 2,
) -> str:
    """Exact reproduction of v3.3.0-nargab CLI non-competitive priority rule for regression."""
    seq = read_seq.upper()
    alt_f = probe["alt_probe"]
    alt_r = revcomp(alt_f)
    ref_f = probe["ref_probe"]
    ref_r = revcomp(ref_f)
    if alt_f in seq or alt_r in seq:
        return "EXACT_ALT"
    if ref_f in seq or ref_r in seq:
        return "EXACT_REF"
    mm = best_flank_mismatches_bidirectional(
        seq, probe["left_flank"], probe["alt"], probe["right_flank"], max_flank_mm
    )
    if mm is not None:
        return "FUZZY_ALT"
    return "NO_HIT"


def load_reference_search_segments(
    fa: pysam.FastaFile,
    *,
    search_scope: str,
    panel_bed: Path | None = None,
    pad_bp: int = 150,
    probes: list[dict[str, Any]] | None = None,
    local_radius_bp: int = 1000,
) -> list[tuple[str, int, str]]:
    """Load merged wildtype reference segments (chrom, start0, uppercase_seq) for homology guard."""
    if search_scope not in VALID_SEARCH_SCOPES:
        raise ValueError(f"Invalid search_scope: {search_scope}")

    raw_intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    chrom_lens = {c: fa.get_reference_length(c) for c in fa.references}

    if search_scope == "full_reference":
        segments: list[tuple[str, int, str]] = []
        for c in fa.references:
            segments.append((c, 0, fa.fetch(c).upper()))
        return segments

    if search_scope == "panel_padded":
        if panel_bed is None or not Path(panel_bed).exists():
            raise ValueError("search_scope='panel_padded' requires an existing panel_bed")
        with Path(panel_bed).open("r", encoding="utf-8") as fh:
            for ln in fh:
                if not ln.strip() or ln.startswith("#"):
                    continue
                parts = ln.split("\t")
                c, s0, e0 = parts[0], int(parts[1]), int(parts[2])
                if c in chrom_lens:
                    raw_intervals[c].append((max(0, s0 - pad_bp), min(chrom_lens[c], e0 + pad_bp)))

    # Always include local_radius_bp around every queried probe so off-BED flanks are covered
    for pr in probes or []:
        c = pr["chrom"]
        p0 = pr["pos"] - 1
        if c in chrom_lens:
            raw_intervals[c].append((max(0, p0 - local_radius_bp), min(chrom_lens[c], p0 + len(pr["ref"]) + local_radius_bp)))

    merged_segments: list[tuple[str, int, str]] = []
    for c, ivs in sorted(raw_intervals.items()):
        ivs_s = sorted(ivs)
        cur_s, cur_e = ivs_s[0]
        for s, e in ivs_s[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                merged_segments.append((c, cur_s, fa.fetch(c, cur_s, cur_e).upper()))
                cur_s, cur_e = s, e
        merged_segments.append((c, cur_s, fa.fetch(c, cur_s, cur_e).upper()))
    return merged_segments


def evaluate_probe_homology_guard(
    probes: list[dict[str, Any]],
    segments: list[tuple[str, int, str]],
    *,
    search_scope: str,
    max_flank_mm: int = 2,
) -> dict[str, dict[str, Any]]:
    """Screen each probe against wildtype reference segments on BOTH strands.

    Uses exact Pigeonhole 3-block seeding over `alt_probe` (0% false negatives) before
    full core-exact + flank-mismatch verification.
    """
    guard_map: dict[str, dict[str, Any]] = {}
    for pr in probes:
        eid = pr["event_id"]
        lf = pr["left_flank"]
        rf = pr["right_flank"]
        rcore = pr["ref"]
        acore = pr["alt"]
        clen = len(acore)

        acore_rc = revcomp(acore)
        lf_rc = revcomp(rf)
        rf_rc = revcomp(lf)

        exact_hits: list[str] = []
        fuzzy_hits: list[tuple[int, str]] = []

        def _strand_seeds(l_exp: str, core_q: str, r_exp: str) -> list[tuple[str, int]]:
            """Return list of (seed_substring, offset_of_seed_from_w0) guaranteeing 0% FN."""
            if max_flank_mm == 0:
                return [(l_exp + core_q + r_exp, 0)]
            if max_flank_mm <= 2 and len(l_exp) >= 8 and len(r_exp) >= 8:
                s1 = l_exp[:-4]
                off1 = 0
                s2 = l_exp[-4:] + core_q + r_exp[:4]
                off2 = len(l_exp) - 4
                s3 = r_exp[4:]
                off3 = len(l_exp) + len(core_q) + 4
                return [(s1, off1), (s2, off2), (s3, off3)]
            return [(core_q, len(l_exp))]

        for chrom, seg_start0, seg_seq in segments:
            seg_len = len(seg_seq)
            for strand, core_q, l_exp, r_exp in (
                ("+", acore, lf, rf),
                ("-", acore_rc, lf_rc, rf_rc),
            ):
                llen_e = len(l_exp)
                rlen_e = len(r_exp)
                plen_e = llen_e + clen + rlen_e
                seen_w0: set[int] = set()
                for seed_str, seed_off in _strand_seeds(l_exp, core_q, r_exp):
                    st = 0
                    while True:
                        hit_pos = seg_seq.find(seed_str, st)
                        if hit_pos < 0:
                            break
                        st = hit_pos + 1
                        w0 = hit_pos - seed_off
                        if w0 in seen_w0 or w0 < 0 or w0 + plen_e > seg_len:
                            continue
                        seen_w0.add(w0)
                        idx = w0 + llen_e
                        # Core MUST match 100% exactly
                        if seg_seq[idx : idx + clen] != core_q:
                            continue
                        w1 = w0 + plen_e
                        l_obs = seg_seq[w0:idx]
                        r_obs = seg_seq[idx + clen : w1]
                        mm = 0
                        for a, b in zip(l_obs, l_exp):
                            if a != b:
                                mm += 1
                                if mm > max_flank_mm:
                                    break
                        if mm <= max_flank_mm:
                            for a, b in zip(r_obs, r_exp):
                                if a != b:
                                    mm += 1
                                    if mm > max_flank_mm:
                                        break
                        if mm <= max_flank_mm:
                            genomic_pos1 = seg_start0 + w0 + 1
                            loc = f"{chrom}:{genomic_pos1}({strand})"
                            if mm == 0:
                                exact_hits.append(loc)
                            else:
                                ext = abs(len(rcore) - len(acore)) + 4
                                ew0 = max(0, w0 - ext)
                                ew1 = min(seg_len, w1 + ext)
                                ext_seq = seg_seq[ew0:ew1]
                                call, _, alt_mm = classify_read_competitive(
                                    ext_seq, lf, rcore, acore, rf, max_flank_mm=max_flank_mm
                                )
                                if call == "ALT" and alt_mm is not None:
                                    fuzzy_hits.append((alt_mm, loc))

        fuzzy_hits.sort(key=lambda x: (x[0], x[1]))
        min_mm: int | None = 0 if exact_hits else (fuzzy_hits[0][0] if fuzzy_hits else None)
        if exact_hits:
            guard_decision = "reject_all_fastq_probe"
            rejection_reason = f"wildtype_exact_collision_in_{search_scope}"
        elif fuzzy_hits:
            guard_decision = "reject_fuzzy_keep_exact"
            rejection_reason = f"wildtype_fuzzy_mm{min_mm}_collision_in_{search_scope}"
        else:
            guard_decision = "accept_competitive_fuzzy"
            rejection_reason = None

        guard_map[eid] = {
            "search_scope": search_scope,
            "guard_decision": guard_decision,
            "rejection_reason": rejection_reason,
            "min_wildtype_collision_mm": min_mm,
            "n_exact_wildtype_collisions": len(exact_hits),
            "n_fuzzy_wildtype_collisions": len(fuzzy_hits),
            "exact_collision_loci": exact_hits[:5],
            "fuzzy_collision_loci": [f"{loc}[mm={m}]" for m, loc in fuzzy_hits[:5]],
        }
    return guard_map


def _pigeonhole_seeds(
    left_flank: str,
    ref_core: str,
    alt_core: str,
    right_flank: str,
    max_flank_mm: int,
) -> tuple[str, ...]:
    """Exact zero-false-negative seed set (both strands) via Pigeonhole Principle.

    When max_flank_mm <= 2 and both flanks >= 8 bp, partitions each probe into 3 pairwise
    disjoint blocks: P1=left[:-4], P2=left[-4:]+core+right[:4], P3=right[4:]. Any read
    matching ref_probe or alt_probe with exact core and <= 2 flank mismatches MUST contain
    at least one block (or its revcomp) verbatim.
    """
    if max_flank_mm == 0:
        cand = [
            left_flank + alt_core + right_flank,
            left_flank + ref_core + right_flank,
        ]
    elif max_flank_mm <= 2 and len(left_flank) >= 8 and len(right_flank) >= 8:
        p1 = left_flank[:-4]
        p3 = right_flank[4:]
        p2_alt = left_flank[-4:] + alt_core + right_flank[:4]
        p2_ref = left_flank[-4:] + ref_core + right_flank[:4]
        cand = [p1, p3, p2_alt, p2_ref]
    else:
        cand = [alt_core, ref_core]
    seen: list[str] = []
    seen_set: set[str] = set()
    for s in cand:
        for t in (s, revcomp(s)):
            if t not in seen_set:
                seen_set.add(t)
                seen.append(t)
    return tuple(seen)


def _iter_fastq_records(fqp: Path):
    """Yield (qname, uppercase_seq) using fast system gzip -dc when available."""
    if str(fqp).endswith(".gz") and shutil.which("gzip"):
        proc = subprocess.Popen(
            ["gzip", "-dc", str(fqp)],
            stdout=subprocess.PIPE,
            text=True,
            bufsize=1 << 20,
        )
        assert proc.stdout is not None
        try:
            fh = proc.stdout
            while True:
                hdr = fh.readline()
                if not hdr:
                    break
                seq = fh.readline().strip().upper()
                fh.readline()
                fh.readline()
                yield normalize_qname(hdr), seq
        finally:
            proc.stdout.close()
            rc = proc.wait()
            if rc != 0:
                raise RuntimeError(f"gzip -dc failed on {fqp} with exit code {rc}")
    else:
        opener = gzip.open if str(fqp).endswith(".gz") else open
        with opener(fqp, "rt") as fh:
            while True:
                hdr = fh.readline()
                if not hdr:
                    break
                seq = fh.readline().strip().upper()
                fh.readline()
                fh.readline()
                yield normalize_qname(hdr), seq


_CPP_EXECUTION_COUNT = 0


def cpp_accelerator_available() -> bool:
    """Return True if the compiled _fast_probe C++17 binary exists next to probes.py."""
    return Path(__file__).resolve().with_name("_fast_probe").exists()


def get_cpp_execution_count() -> int:
    """Return the cumulative count of completed C++ _fast_probe executions in this process."""
    return _CPP_EXECUTION_COUNT


def _scan_with_cpp_accelerator(
    fq_paths: list[Path],
    probes: list[dict[str, Any]],
    *,
    eff_k: int,
    also_legacy: bool,
) -> tuple[dict[str, dict[str, int]], dict[str, tuple[int, int, int]]] | None:
    """Invoke compiled _fast_probe binary if present; returns None to trigger pure-Python fallback."""
    bin_p = Path(__file__).resolve().with_name("_fast_probe")
    if not bin_p.exists():
        return None
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False, encoding="utf-8") as tf:
        probe_tsv = Path(tf.name)
        for pr in probes:
            tf.write(f"{pr['event_id']}\t{pr['left_flank']}\t{pr['ref']}\t{pr['alt']}\t{pr['right_flank']}\n")
    try:
        # Stream all FASTQs (plain or .gz) cleanly into _fast_probe stdin
        proc = subprocess.Popen(
            [str(bin_p), str(probe_tsv), str(eff_k), "1" if also_legacy else "0"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        assert proc.stdin is not None and proc.stdout is not None
        for fqp in fq_paths:
            if str(fqp).endswith(".gz"):
                zp = subprocess.Popen(["gzip", "-dc", str(fqp)], stdout=subprocess.PIPE)
                assert zp.stdout is not None
                shutil.copyfileobj(zp.stdout, proc.stdin, length=1 << 20)
                zp.stdout.close()
                if zp.wait() != 0:
                    raise RuntimeError(f"gzip -dc failed on {fqp}")
            else:
                with fqp.open("rb") as fh:
                    shutil.copyfileobj(fh, proc.stdin, length=1 << 20)
        proc.stdin.close()
        out_bytes = proc.stdout.read()
        err_bytes = proc.stderr.read() if proc.stderr else b""
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"_fast_probe failed (rc={rc}): {err_bytes.decode(errors='ignore')}")
    finally:
        probe_tsv.unlink(missing_ok=True)

    raw: dict[str, dict[str, int]] = {}
    frags: dict[str, tuple[int, int, int]] = {}
    for ln in out_bytes.decode("utf-8").splitlines():
        if not ln.strip():
            continue
        parts = ln.split("\t")
        eid = parts[0]
        raw[eid] = {
            "legacy_exact_alt_reads": int(parts[1]),
            "legacy_fuzzy_alt_reads": int(parts[2]),
            "legacy_exact_ref_reads": int(parts[3]),
            "comp_exact_alt_reads": int(parts[5]),
            "comp_fuzzy_alt_reads": int(parts[6]),
            "comp_ref_reads": int(parts[7]),
            "comp_ambiguous_reads": int(parts[8]),
        }
        # (legacy_fz_frags, clean_exact_frags, clean_fuzzy_frags)
        frags[eid] = (int(parts[4]), int(parts[9]), int(parts[10]))
    global _CPP_EXECUTION_COUNT
    _CPP_EXECUTION_COUNT += 1
    return raw, frags


def scan_fastq_probes(
    fq_paths: list[Path],
    probes: list[dict[str, Any]],
    *,
    probe_mode: str = "guarded_competitive",
    max_flank_mm: int = 2,
    guard_map: dict[str, dict[str, Any]] | None = None,
    also_compute_legacy: bool = False,
    force_python: bool = False,
) -> dict[str, dict[str, Any]]:
    """Scan paired-end or single-end FASTQ files and return raw + accepted read/fragment counts.

    Uses compiled _fast_probe accelerator when available (verified bit-exact against pure Python),
    with automatic pure-Python Pigeonhole fallback. Never substitutes 0 for rejected probes.
    """
    if probe_mode not in VALID_PROBE_MODES:
        raise ValueError(f"Invalid probe_mode: {probe_mode}")
    if probe_mode == "guarded_competitive" and guard_map is None:
        raise ValueError("probe_mode='guarded_competitive' requires guard_map from evaluate_probe_homology_guard")

    raw: dict[str, dict[str, Any]] = {}
    frag_sets: dict[str, dict[str, set[str]]] = {}
    for pr in probes:
        eid = pr["event_id"]
        raw[eid] = {
            "legacy_exact_alt_reads": 0,
            "legacy_fuzzy_alt_reads": 0,
            "legacy_exact_ref_reads": 0,
            "comp_exact_alt_reads": 0,
            "comp_fuzzy_alt_reads": 0,
            "comp_ref_reads": 0,
            "comp_ambiguous_reads": 0,
        }
        frag_sets[eid] = {
            "legacy_fuzzy_alt": set(),
            "comp_exact_alt": set(),
            "comp_fuzzy_alt": set(),
            "comp_ref": set(),
            "comp_ambig": set(),
        }

    if not fq_paths:
        out_empty: dict[str, dict[str, Any]] = {}
        for pr in probes:
            eid = pr["event_id"]
            out_empty[eid] = {
                "probe_mode": probe_mode,
                "fastq_status": "not_provided",
                "rejection_reason": None,
                "accepted_alt_reads": None,
                "accepted_alt_fragments": None,
                **raw[eid],
                "guard": (guard_map or {}).get(eid),
            }
        return out_empty

    eff_k = 0 if (probe_mode == "exact_only" and not also_compute_legacy) else max_flank_mm
    cpp_frags: dict[str, tuple[int, int, int]] | None = None
    if not force_python:
        cpp_res = _scan_with_cpp_accelerator(
            fq_paths,
            probes,
            eff_k=eff_k,
            also_legacy=(probe_mode == "legacy_cli" or also_compute_legacy),
        )
        if cpp_res is not None:
            raw, cpp_frags = cpp_res

    if cpp_frags is None:
        prepared = []
        all_ge8 = True
        seed8_to_pidx: dict[str, list[int]] = defaultdict(list)
        for pidx, pr in enumerate(probes):
            seeds = _pigeonhole_seeds(pr["left_flank"], pr["ref"], pr["alt"], pr["right_flank"], eff_k)
            if any(len(s) < 8 for s in seeds):
                all_ge8 = False
            else:
                for s in seeds:
                    s8 = s[:8]
                    if pidx not in seed8_to_pidx[s8]:
                        seed8_to_pidx[s8].append(pidx)
            prepared.append((pr, seeds))

        use_k8_index = all_ge8 and len(probes) >= 12
        seed8_lookup = dict(seed8_to_pidx) if use_k8_index else {}

        for fqp in fq_paths:
            for qname, seq in _iter_fastq_records(fqp):
                if use_k8_index:
                    cand_idxs: set[int] = set()
                    n_s = len(seq)
                    for pos_i in range(0, n_s - 7):
                        hits = seed8_lookup.get(seq[pos_i : pos_i + 8])
                        if hits is not None:
                            cand_idxs.update(hits)
                    if not cand_idxs:
                        continue
                    iter_pidxs = cand_idxs
                else:
                    iter_pidxs = range(len(prepared))

                for pidx in iter_pidxs:
                    pr, seeds = prepared[pidx]
                    if not use_k8_index and not any(sd in seq for sd in seeds):
                        continue
                    eid = pr["event_id"]
                    rstat = raw[eid]
                    fsets = frag_sets[eid]

                    if probe_mode == "legacy_cli" or also_compute_legacy:
                        lcall = classify_read_legacy_cli(seq, pr, max_flank_mm=max_flank_mm)
                        if lcall == "EXACT_ALT":
                            rstat["legacy_exact_alt_reads"] += 1
                            rstat["legacy_fuzzy_alt_reads"] += 1
                            fsets["legacy_fuzzy_alt"].add(qname)
                        elif lcall == "FUZZY_ALT":
                            rstat["legacy_fuzzy_alt_reads"] += 1
                            fsets["legacy_fuzzy_alt"].add(qname)
                        elif lcall == "EXACT_REF":
                            rstat["legacy_exact_ref_reads"] += 1
                        if probe_mode == "legacy_cli":
                            continue

                    call, _, _ = classify_read_competitive(
                        seq, pr["left_flank"], pr["ref"], pr["alt"], pr["right_flank"], max_flank_mm=eff_k
                    )
                    if call == "ALT":
                        rstat["comp_fuzzy_alt_reads"] += 1
                        fsets["comp_fuzzy_alt"].add(qname)
                    elif call == "REF":
                        rstat["comp_ref_reads"] += 1
                        fsets["comp_ref"].add(qname)
                    elif call == "AMBIGUOUS":
                        rstat["comp_ambiguous_reads"] += 1
                        fsets["comp_ambig"].add(qname)

                    if eff_k > 0:
                        call0, _, _ = classify_read_competitive(
                            seq, pr["left_flank"], pr["ref"], pr["alt"], pr["right_flank"], max_flank_mm=0
                        )
                        if call0 == "ALT":
                            rstat["comp_exact_alt_reads"] += 1
                            fsets["comp_exact_alt"].add(qname)
                    elif call == "ALT":
                        rstat["comp_exact_alt_reads"] += 1
                        fsets["comp_exact_alt"].add(qname)

    results: dict[str, dict[str, Any]] = {}
    for pr in probes:
        eid = pr["event_id"]
        rstat = raw[eid]
        ginfo = (guard_map or {}).get(eid)

        if cpp_frags is not None:
            leg_fz_frags, clean_exact_frags, clean_fuzzy_frags = cpp_frags[eid]
        else:
            fsets = frag_sets[eid]
            non_alt_frags = fsets["comp_ref"] | fsets["comp_ambig"]
            leg_fz_frags = len(fsets["legacy_fuzzy_alt"])
            clean_exact_frags = len(fsets["comp_exact_alt"] - non_alt_frags)
            clean_fuzzy_frags = len(fsets["comp_fuzzy_alt"] - non_alt_frags)

        if probe_mode == "legacy_cli":
            status = "evaluated_accepted"
            rej = None
            acc_reads: int | None = rstat["legacy_fuzzy_alt_reads"]
            acc_frags: int | None = leg_fz_frags
        elif probe_mode == "exact_only":
            status = "evaluated_accepted"
            rej = None
            acc_reads = rstat["comp_exact_alt_reads"]
            acc_frags = clean_exact_frags
        elif probe_mode == "competitive_fuzzy":
            status = "evaluated_accepted"
            rej = None
            acc_reads = rstat["comp_fuzzy_alt_reads"]
            acc_frags = clean_fuzzy_frags
        elif probe_mode == "repeat_mask_baseline":
            if pr.get("repeat_ctx", False):
                status = "rejected_repeat_mask"
                rej = "repeat_or_homopolymer_context_masked"
                acc_reads = None
                acc_frags = None
            else:
                status = "evaluated_accepted"
                rej = None
                acc_reads = rstat["comp_fuzzy_alt_reads"]
                acc_frags = clean_fuzzy_frags
        elif probe_mode == "guarded_competitive":
            assert ginfo is not None
            gdec = ginfo["guard_decision"]
            if gdec == "reject_all_fastq_probe":
                status = "rejected_homology"
                rej = ginfo["rejection_reason"]
                acc_reads = None
                acc_frags = None
            elif gdec == "reject_fuzzy_keep_exact":
                status = "evaluated_exact_only_fuzzy_rejected"
                rej = ginfo["rejection_reason"]
                acc_reads = rstat["comp_exact_alt_reads"]
                acc_frags = clean_exact_frags
            else:
                status = "evaluated_accepted"
                rej = None
                acc_reads = rstat["comp_fuzzy_alt_reads"]
                acc_frags = clean_fuzzy_frags
        else:
            raise AssertionError(probe_mode)

        results[eid] = {
            "probe_mode": probe_mode,
            "fastq_status": status,
            "rejection_reason": rej,
            "accepted_alt_reads": acc_reads,
            "accepted_alt_fragments": acc_frags,
            "comp_exact_alt_fragments": clean_exact_frags,
            "comp_fuzzy_alt_fragments": clean_fuzzy_frags,
            **rstat,
            "guard": ginfo,
        }
    return results
