"""Run provenance, config digest hashing, and fail-loud checkpoint aggregation."""
from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

AUDITOR_VERSION = "2.2.2-ismb2027"
REPO_ROOT = Path(__file__).resolve().parents[2]


class MissingCheckpointError(RuntimeError):
    """Raised when expected per-sample checkpoints are missing or incomplete."""


class CheckpointDigestMismatchError(RuntimeError):
    """Raised when a checkpoint was produced with stale parameters or code."""


def sha256_file(path: Path, max_bytes: int | None = None) -> str:
    h = hashlib.sha256()
    read_total = 0
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            if max_bytes is not None and read_total + len(chunk) > max_bytes:
                chunk = chunk[: max_bytes - read_total]
                h.update(chunk)
                break
            h.update(chunk)
            read_total += len(chunk)
    return h.hexdigest()


def compute_auditor_code_sha256() -> tuple[str, dict[str, str]]:
    """Hash all auditor Python/C++ sources, benchmark scripts, and CLI entrypoints."""
    per_file: dict[str, str] = {}
    agg = hashlib.sha256()
    targets: list[Path] = []
    targets.extend(sorted((REPO_ROOT / "src/auditor").glob("*.py")))
    targets.extend(sorted((REPO_ROOT / "src/auditor").glob("*.cpp")))
    if (REPO_ROOT / "src/benchmarks").exists():
        targets.extend(sorted((REPO_ROOT / "src/benchmarks").glob("*.py")))
    for top_py in ("audit_cli.py", "benchmark.py"):
        tp = REPO_ROOT / top_py
        if tp.exists():
            targets.append(tp)
    for p in sorted(set(targets)):
        rel = p.relative_to(REPO_ROOT).as_posix()
        d = sha256_file(p)
        per_file[rel] = d
        agg.update(f"{rel}:{d}\n".encode("utf-8"))
    return agg.hexdigest(), per_file


def collect_tool_versions() -> dict[str, str]:
    """Capture deterministic runtime environment and key bioinformatics tool versions."""
    out: dict[str, str] = {
        "python": platform.python_version(),
        "platform": platform.platform(),
    }
    try:
        import pysam
        out["pysam"] = pysam.__version__
    except Exception:
        pass
    try:
        import numpy
        out["numpy"] = numpy.__version__
    except Exception:
        pass
    try:
        import pandas
        out["pandas"] = pandas.__version__
    except Exception:
        pass
    def _resolve_tool(exe: str, env_dir_key: str) -> str | None:
        env_dir = os.environ.get(env_dir_key)
        if env_dir:
            cand = Path(env_dir) / exe
            if cand.exists():
                return str(cand)
        return shutil.which(exe)

    tool_specs = [
        ("g++", "g++", ["--version"], "SOMATIC_AUDIT_CXX_BIN"),
        ("samtools", "samtools", ["--version"], "SOMATIC_AUDIT_BIO_BIN"),
        ("bcftools", "bcftools", ["--version"], "SOMATIC_AUDIT_BIO_BIN"),
        ("minimap2", "minimap2", ["--version"], "SOMATIC_AUDIT_BIO_BIN"),
        ("freebayes", "freebayes", ["--version"], "SOMATIC_AUDIT_BIO_BIN"),
        ("lofreq", "lofreq", ["version"], "SOMATIC_AUDIT_CALLER_BIN"),
        ("gatk", "gatk", ["--version"], "SOMATIC_AUDIT_GATK_BIN"),
    ]
    for name, exe, args, env_key in tool_specs:
        resolved = _resolve_tool(exe, env_key)
        if not resolved:
            continue
        try:
            r = subprocess.run([resolved, *args], capture_output=True, text=True, timeout=8)
            txt = (r.stdout or r.stderr or "").strip().splitlines()
            if txt:
                out[name] = txt[0][:120]
        except Exception:
            pass
    return out


def _portable_path(p: Path) -> str:
    rp = p.resolve()
    try:
        return rp.relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return rp.name


def compute_config_digest(config: dict[str, Any]) -> str:
    canonical = json.dumps(config, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def summarize_input_file(path: Path | None, hash_full: bool = False) -> dict[str, Any] | None:
    if path is None:
        return None
    p = Path(path)
    if not p.exists():
        return {"path": _portable_path(p), "exists": False}
    st = p.stat()
    info: dict[str, Any] = {
        "path": _portable_path(p),
        "exists": True,
        "size_bytes": st.st_size,
    }
    if hash_full or st.st_size <= (64 << 20):
        info["sha256"] = sha256_file(p)
    else:
        info["sha256_head16mb"] = sha256_file(p, max_bytes=16 << 20)
        fai = Path(str(p) + ".fai")
        if fai.exists():
            info["fai_sha256"] = sha256_file(fai)
    return info


def build_run_manifest(
    *,
    run_id: str,
    execution_mode: str,
    config: dict[str, Any],
    inputs: dict[str, Path | None] | None = None,
    tool_versions: dict[str, str] | None = None,
    upstream_run_ids: list[str] | None = None,
) -> dict[str, Any]:
    if execution_mode not in ("fresh_extraction", "fresh_raw_fastq_run", "archived_reextraction", "legacy_replay"):
        raise ValueError(f"Invalid execution_mode: {execution_mode}")
    code_sha, file_shas = compute_auditor_code_sha256()
    cfg_with_code = {**config, "_auditor_version": AUDITOR_VERSION, "_code_sha256": code_sha}
    return {
        "run_id": run_id,
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "execution_mode": execution_mode,
        "auditor_version": AUDITOR_VERSION,
        "auditor_module_dir": "src/auditor",
        "code_sha256": code_sha,
        "module_file_sha256": file_shas,
        "config": config,
        "config_digest": compute_config_digest(cfg_with_code),
        "inputs": {k: summarize_input_file(v) for k, v in (inputs or {}).items()},
        "tool_versions": tool_versions if tool_versions is not None else collect_tool_versions(),
        "upstream_run_ids": upstream_run_ids or [],
    }


def strict_aggregate_checkpoints(
    expected_ids: list[str],
    ckpt_dir: Path,
    *,
    required_config_digest: str | None = None,
) -> list[dict[str, Any]]:
    """Load all expected checkpoints or fail loudly with exact missing/stale IDs."""
    missing: list[str] = []
    incomplete: list[str] = []
    stale: list[str] = []
    loaded: list[dict[str, Any]] = []

    for sid in expected_ids:
        p = ckpt_dir / f"{sid}.json"
        if not p.exists():
            missing.append(sid)
            continue
        try:
            payload = json.loads(p.read_text(encoding="utf-8"))
        except Exception:
            incomplete.append(sid)
            continue
        if payload.get("status") != "complete":
            incomplete.append(sid)
            continue
        if required_config_digest is not None and payload.get("config_digest") != required_config_digest:
            stale.append(sid)
            continue
        loaded.append(payload)

    if missing or incomplete:
        raise MissingCheckpointError(
            f"Checkpoint aggregation failed in {ckpt_dir}: "
            f"missing={len(missing)} ({missing[:10]}), incomplete={len(incomplete)} ({incomplete[:10]})"
        )
    if stale:
        raise CheckpointDigestMismatchError(
            f"Stale config_digest in {ckpt_dir} (expected {required_config_digest}): "
            f"stale={len(stale)} ({stale[:10]})"
        )
    return loaded
