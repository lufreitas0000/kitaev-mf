"""Shared ACID provenance helpers for Wave-3 HC-04 benchmark exports (conventions-v3.0)."""

from __future__ import annotations

import datetime
import hashlib
import json
import os
import subprocess
from pathlib import Path
from typing import Any


def atomic_write_text(path: Path, text: str) -> None:
    """Atomically write UTF-8 text to ``path`` via same-filesystem temporary file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def git_provenance(repo_root: Path) -> tuple[str, bool]:
    """Return ``(head_sha, git_dirty)`` ignoring untracked files under ``wave3/``."""
    sha = subprocess.check_output(
        ["git", "--no-optional-locks", "-C", str(repo_root), "rev-parse", "HEAD"], text=True
    ).strip()
    st = subprocess.check_output(
        ["git", "--no-optional-locks", "-C", str(repo_root), "status", "--porcelain"], text=True
    )
    dirty_lines = [
        ln for ln in st.splitlines() if ln.strip() and "data/processed/benchmarks/wave3/" not in ln
    ]
    return sha, len(dirty_lines) > 0


def write_acid_benchmark(
    dat_path: Path,
    *,
    dataset: str,
    description: str,
    columns: list[str],
    rows: list[str],
    geometry: str,
    parameters: dict[str, Any],
    repo_root: Path,
    unit_convention: str = "conventions-v3.0 (internal Pauli kernel; J_spin12 = 4*J_Pauli, h_spin12 = 2*h_Pauli)",
) -> Path:
    """Atomically write a ``.dat`` table and matching SHA-256 ``.meta.json`` sidecar."""
    sha, is_dirty = git_provenance(repo_root)
    now_iso = datetime.datetime.now(datetime.timezone.utc).isoformat()
    header = [
        f"# Benchmark: {dat_path.name}",
        f"# Generated: {now_iso}",
        f"# Git Commit: {sha[:7]} ({sha})",
        f"# Git Dirty: {str(is_dirty).lower()}",
        "# Conventions: conventions-v3.0 (J_spin12 = 4*J_Pauli, h_spin12 = 2*h_Pauli, Bloch phase exp(-i k.R))",
        f"# Description: {description}",
        f"# Columns: {'  '.join(columns)}",
        "#" + "-" * 78,
        " ".join(columns),
    ]
    atomic_write_text(dat_path, "\n".join(header + rows) + "\n")
    digest = hashlib.sha256(dat_path.read_bytes()).hexdigest()
    meta = {
        "schema_version": 2,
        "conventions_version": "conventions-v3.0",
        "dataset": dataset,
        "source_repo": "kitaev-mf",
        "hypothesis_contract": "HC-04",
        "git_sha": sha,
        "git_dirty": is_dirty,
        "generated_utc": now_iso,
        "sha256": digest,
        "unit_convention": unit_convention,
        "geometry": geometry,
        "n_rows": len(rows),
        "columns": columns,
        "parameters": parameters,
    }
    meta_path = dat_path.with_suffix(".meta.json")
    atomic_write_text(meta_path, json.dumps(meta, indent=2, sort_keys=True) + "\n")
    return meta_path


def fmt_opt(val: float | None, width: int = 12, prec: int = 6) -> str:
    """Format an optional float cleanly as fixed-width decimal or ``nan``."""
    if val is None or not (val == val):
        return f"{'nan':>{width}s}"
    return f"{val:{width}.{prec}f}"
