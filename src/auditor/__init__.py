"""Unified cross-layer physical truth auditing engine (ISMB/ECCB 2027)."""
from src.auditor.provenance import (
    AUDITOR_VERSION,
    CheckpointDigestMismatchError,
    MissingCheckpointError,
    build_run_manifest,
    compute_auditor_code_sha256,
    compute_config_digest,
    strict_aggregate_checkpoints,
)

__all__ = [
    "AUDITOR_VERSION",
    "CheckpointDigestMismatchError",
    "MissingCheckpointError",
    "build_run_manifest",
    "compute_auditor_code_sha256",
    "compute_config_digest",
    "strict_aggregate_checkpoints",
]
