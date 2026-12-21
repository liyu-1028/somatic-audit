"""Portable parallel paired-end alignment helper for StressGrid benchmark runs.

Uses `minimap2` (or `bwa mem`) and `samtools` discovered via `PATH` (or optional
`SOMATIC_AUDIT_BIO_BIN` environment variable) and temporary scratch space in `/dev/shm`
when available (falling back to the system temporary directory).
"""
from __future__ import annotations

import concurrent.futures as cf
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any


def _tmp_root() -> Path:
    shm = Path("/dev/shm")
    if shm.is_dir() and os.access(shm, os.W_OK):
        p = shm / "somatic_audit_tmp"
    else:
        p = Path(tempfile.gettempdir()) / "somatic_audit_tmp"
    p.mkdir(parents=True, exist_ok=True)
    return p


def _resolve_bin(exe: str) -> str:
    env_dir = os.environ.get("SOMATIC_AUDIT_BIO_BIN")
    if env_dir:
        cand = Path(env_dir) / exe
        if cand.exists():
            return str(cand)
    found = shutil.which(exe)
    if found:
        return found
    raise FileNotFoundError(f"Required executable `{exe}` not found in PATH or SOMATIC_AUDIT_BIO_BIN.")


def fast_align_chunk_multiplexed(
    chunk_tasks: list[dict[str, Any]],
    out_bam_dir: Path,
    aligner: str = "minimap2",
    ref_target: Path | None = None,
    postalt_cmd: list[str] | None = None,
    threads: int = 8,
    sort_workers: int = 4,
) -> float:
    """Align paired-end FASTQ chunks to coordinate-sorted, indexed BAMs."""
    out_bam_dir.mkdir(parents=True, exist_ok=True)
    needed = [t for t in chunk_tasks if not (out_bam_dir / f"{t['sample_id']}.bam.bai").exists()]
    if not needed:
        return 0.0
    if ref_target is None:
        raise ValueError("ref_target (minimap2 .mmi or bwa index prefix) must be provided.")

    t0 = time.perf_counter()
    samtools = _resolve_bin("samtools")
    aln_bin = _resolve_bin("minimap2" if aligner == "minimap2" else "bwa")
    env = {**os.environ, "TMPDIR": str(_tmp_root())}
    per_worker_threads = max(1, threads // max(1, min(sort_workers, len(needed))))

    def _align_one(task: dict[str, Any]) -> None:
        sid = task["sample_id"]
        if "r1_path" in task and Path(task["r1_path"]).exists():
            p1, p2 = Path(task["r1_path"]), Path(task["r2_path"])
        else:
            od = Path(task["out_dir"])
            p1, p2 = od / f"{sid}.R1.fastq.gz", od / f"{sid}.R2.fastq.gz"
        bam_p = out_bam_dir / f"{sid}.bam"
        if aligner == "minimap2":
            cmd_aln = [aln_bin, "-ax", "sr", "-Y", "-t", str(per_worker_threads), str(ref_target), str(p1), str(p2)]
        elif aligner == "bwa_mem":
            cmd_aln = [aln_bin, "mem", "-M", "-Y", "-t", str(per_worker_threads), str(ref_target), str(p1), str(p2)]
        else:
            raise ValueError(f"Unknown aligner: {aligner}")

        p_aln = subprocess.Popen(cmd_aln, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=env)
        p_mid = None
        if postalt_cmd:
            p_mid = subprocess.Popen(postalt_cmd, stdin=p_aln.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=env)
            assert p_aln.stdout is not None
            p_aln.stdout.close()
            sort_in = p_mid.stdout
        else:
            sort_in = p_aln.stdout

        p_sort = subprocess.Popen(
            [samtools, "sort", "-l", "1", "-@", "1", "-m", "384M", "-o", str(bam_p), "-"],
            stdin=sort_in,
            stderr=subprocess.DEVNULL,
            env=env,
        )
        if sort_in is not None:
            sort_in.close()
        rc_sort = p_sort.wait()
        rc_mid = p_mid.wait() if p_mid is not None else 0
        rc_aln = p_aln.wait()
        if rc_aln != 0 or rc_mid != 0 or rc_sort != 0:
            bam_p.unlink(missing_ok=True)
            raise RuntimeError(f"Alignment failed for {sid}: aln={rc_aln}, postalt={rc_mid}, sort={rc_sort}")
        subprocess.run([samtools, "index", str(bam_p)], check=True, env=env)

    with cf.ThreadPoolExecutor(max_workers=max(1, min(sort_workers, len(needed)))) as pool:
        list(pool.map(_align_one, needed))

    return round(time.perf_counter() - t0, 2)
