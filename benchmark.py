#!/usr/bin/env python3
"""Unified CLI entrypoint for the somatic-audit Mechanistic Pipeline Auditor & Benchmark Suite."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def _run_py(rel_script: str, extra: list[str] | None = None) -> int:
    cmd = [sys.executable, str(ROOT / rel_script), *(extra or [])]
    return subprocess.run(cmd, cwd=str(ROOT)).returncode


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="benchmark.py",
        description="somatic-audit: Mechanistic Evidence-Layer Auditor & Somatic NGS Benchmark Suite (ISMB/ECCB 2027)",
    )
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_test = sub.add_parser("test", help="Run unit counterexamples, C++/Python parity, and optional PoN/indel checks.")
    p_test.add_argument("--unit-only", action="store_true", help="Run standalone synthetic counterexamples only.")
    p_test.add_argument("--require-cpp", action="store_true", help="Fail if compiled C++ _fast_probe binary is missing.")
    p_test.add_argument("--out-json", type=str, default=None, help="Optional output path for machine-readable test log.")
    sub.add_parser("e1", help="Run Experiment 1 (probe guard ablation + archived 126-event attribution audit).")
    sub.add_parser("e2", help="Run Experiment 2 (full 540-sample StressGrid pre-threshold audit).")
    sub.add_parser("e3", help="Run Experiment 3 (21-run wet-lab SEQC2 paired somatic benchmark; 13 unique BAM pairs).")
    sub.add_parser("e4", help="Run Experiment 4 (read-only cross-modality frozen reconciliation).")
    p_rec = sub.add_parser("reconcile", help="Verify strict event-level conservation & provenance assertions across E1-E4 ledgers.")
    p_rec.add_argument("--full-local", action="store_true", help="Also verify unversioned local raw VCF/checkpoint caches.")
    sub.add_parser("figures", help="Regenerate publication Figures 1-4 (PDF + 300-DPI PNG) from verified evaluation JSONs.")

    p_aud = sub.add_parser("audit", help="Run the standalone multi-layer short-variant auditor CLI.")
    p_aud.add_argument("audit_args", nargs=argparse.REMAINDER, help="Arguments passed to audit_cli.py")

    ns = ap.parse_args(argv)
    if ns.cmd == "test":
        extra_t: list[str] = []
        if ns.unit_only:
            extra_t.append("--unit-only")
        if ns.require_cpp:
            extra_t.append("--require-cpp")
        if ns.out_json:
            extra_t.extend(["--out-json", ns.out_json])
        return _run_py("src/auditor/test_audit_checklist.py", extra_t)
    if ns.cmd == "e1":
        return _run_py("src/benchmarks/exp1_attribution_and_probes.py")
    if ns.cmd == "e2":
        return _run_py("src/benchmarks/exp2_stressgrid_full540.py")
    if ns.cmd == "e3":
        return _run_py("src/benchmarks/exp3_wetlab_seqc2_paired.py")
    if ns.cmd == "e4":
        return _run_py("src/benchmarks/exp4_multimodality_reconcile.py")
    if ns.cmd == "reconcile":
        extra_r = ["--full-local"] if ns.full_local else []
        return _run_py("src/benchmarks/reconcile_ismb2027.py", extra_r)
    if ns.cmd == "figures":
        return _run_py("src/benchmarks/render_ismb_figures_tables.py")
    if ns.cmd == "audit":
        return _run_py("audit_cli.py", ns.audit_args)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
