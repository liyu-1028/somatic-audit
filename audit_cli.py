#!/usr/bin/env python3
"""Public CLI entry point for somatic-audit (unified src.auditor engine)."""
from __future__ import annotations

from src.auditor.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
