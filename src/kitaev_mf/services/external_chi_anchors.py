"""ADR-003 external susceptibility anchor loader (`kitaev-numerics#31`).

Loads exact static zero-field spin-ED susceptibility exports from
``data/external/kitaev_numerics/zero_field_susceptibility_n8_n12_n18.dat`` paired with its
sibling ``.meta.json`` sidecar, enforcing fail-closed SHA-256 and provenance field verification
(`source_repo`, 40-char `git_sha`, `unit_convention`, `geometry`) in pinned canonical mode.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Final, Literal

KITAEV_NUMERICS_CHI_EXPORT_SHA256: Final[str] = (
    "ddfa082714e5409f40eb21cc3144a8cb5fc07dfc5f4f3ab7bf9be60cd6f92c9c"
)
KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA: Final[str] = "7df0f77177a1c224f1973cd095b15357af616fc0"
KITAEV_NUMERICS_CHI_SOURCE_REPO: Final[str] = "kitaev-numerics"
KITAEV_NUMERICS_CHI_UNIT_CONVENTION: Final[str] = "pauli_k_minus_one_field_111"
KITAEV_NUMERICS_CHI_GEOMETRY: Final[str] = "periodic_honeycomb_tori_2x2_2x3_3x3_N8_N12_N18"

DEFAULT_CHI_EXPORT_REL_PATH: Final[Path] = (
    Path("data") / "external" / "kitaev_numerics" / "zero_field_susceptibility_n8_n12_n18.dat"
)
_HEX40_RE = re.compile(r"^[0-9a-f]{40}$")
_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")


def default_external_chi_export_path() -> Path:
    """Resolve canonical verified external export path inside the repository."""
    return Path(__file__).resolve().parents[3] / DEFAULT_CHI_EXPORT_REL_PATH


@dataclass(frozen=True, slots=True)
class ExternalSusceptibilityAnchor:
    """Verified external static susceptibility row (`Pauli K=-1, [111]`)."""

    n_sites: int
    nx: int
    ny: int
    div3: int
    g0: int
    energy_per_site: float
    first_gap: float
    chi_iso_111: float
    chi_adiab_111: float
    chi_iso_111_spin_half: float
    chi_adiab_111_spin_half: float
    w111_min_eig: float
    w111_max_eig: float
    method: str
    source_sha256: str
    source_mode: Literal["canonical_export", "custom_file"]
    source_path: str
    source_repo: str | None = None
    source_git_sha: str | None = None
    unit_convention: str | None = None
    geometry: str | None = None


def _validate_pinned_canonical_meta(
    meta: dict[str, object], actual_sha256: str, path: Path
) -> None:
    if meta.get("sha256") != actual_sha256:
        raise ValueError(
            f"Metadata SHA-256 mismatch for {path}: meta={meta.get('sha256')} actual={actual_sha256}"
        )
    expected_fields = {
        "source_repo": KITAEV_NUMERICS_CHI_SOURCE_REPO,
        "git_sha": KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA,
        "unit_convention": KITAEV_NUMERICS_CHI_UNIT_CONVENTION,
        "geometry": KITAEV_NUMERICS_CHI_GEOMETRY,
    }
    for key, exp_val in expected_fields.items():
        if meta.get(key) != exp_val:
            raise ValueError(
                f"Pinned metadata {key!r} mismatch for {path}: "
                f"got {meta.get(key)!r}, expected {exp_val!r}"
            )


def load_kitaev_numerics_chi_anchors(
    dat_path: str | Path | None = None,
    *,
    require_canonical_hash: bool = True,
    verify_meta: bool = True,
) -> tuple[ExternalSusceptibilityAnchor, ...]:
    """Load `kitaev-numerics#31` static susceptibility anchors from verified external `.dat`.

    When ``dat_path is None``, reads ``data/external/kitaev_numerics/zero_field_susceptibility_n8_n12_n18.dat``
    directly with full SHA-256 and sibling ``.meta.json`` verification.
    - Missing ``.dat`` files raise ``FileNotFoundError`` (never silently falling back).
    - In pinned mode (``require_canonical_hash=True``), ``verify_meta=True`` is mandatory (passing
      ``verify_meta=False`` raises ``ValueError``) and requires the sibling ``.meta.json`` to exist
      and match ``sha256``, ``source_repo``, ``git_sha``, ``unit_convention``, and ``geometry``.
    - In custom mode (``require_canonical_hash=False``), computes the actual SHA-256 digest and
      verifies any present sibling ``.meta.json`` checksum and provenance types, marking rows
      ``source_mode="custom_file"`` unless both canonical bytes and verified pinned metadata match.
    """
    if require_canonical_hash and not verify_meta:
        raise ValueError(
            "verify_meta=False cannot be combined with require_canonical_hash=True; "
            "pinned canonical exports require full sidecar provenance verification."
        )
    path = default_external_chi_export_path() if dat_path is None else Path(dat_path)
    if not path.is_file():
        raise FileNotFoundError(f"Requested susceptibility anchor file not found: {path}")

    raw_bytes = path.read_bytes()
    actual_sha256 = hashlib.sha256(raw_bytes).hexdigest()
    is_canonical_hash = actual_sha256 == KITAEV_NUMERICS_CHI_EXPORT_SHA256
    if require_canonical_hash and not is_canonical_hash:
        raise ValueError(
            f"Susceptibility anchor SHA-256 mismatch for {path}: "
            f"actual={actual_sha256} expected={KITAEV_NUMERICS_CHI_EXPORT_SHA256}"
        )

    meta_path = path.with_suffix(".meta.json")
    source_repo: str | None = None
    source_git_sha: str | None = None
    unit_conv: str | None = None
    geom: str | None = None
    meta_is_canonical = False

    if require_canonical_hash and verify_meta and not meta_path.is_file():
        raise FileNotFoundError(
            f"Missing required provenance metadata sidecar for canonical export: {meta_path}"
        )

    if meta_path.is_file():
        raw_meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if not isinstance(raw_meta, dict) or not isinstance(raw_meta.get("sha256"), str):
            raise ValueError(f"Invalid susceptibility metadata sidecar: {meta_path}")
        if not _HEX64_RE.match(raw_meta["sha256"]):
            raise ValueError(f"Invalid sha256 format in sidecar: {meta_path}")
        if verify_meta and raw_meta["sha256"] != actual_sha256:
            raise ValueError(
                f"Metadata SHA-256 mismatch for {path}: "
                f"meta={raw_meta['sha256']} actual={actual_sha256}"
            )
        if require_canonical_hash and verify_meta:
            _validate_pinned_canonical_meta(raw_meta, actual_sha256, path)
            meta_is_canonical = True
        elif verify_meta:
            meta_is_canonical = (
                is_canonical_hash
                and raw_meta.get("sha256") == actual_sha256
                and raw_meta.get("source_repo") == KITAEV_NUMERICS_CHI_SOURCE_REPO
                and raw_meta.get("git_sha") == KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA
                and raw_meta.get("unit_convention") == KITAEV_NUMERICS_CHI_UNIT_CONVENTION
                and raw_meta.get("geometry") == KITAEV_NUMERICS_CHI_GEOMETRY
            )
        sr_val = raw_meta.get("source_repo")
        gs_val = raw_meta.get("git_sha")
        uc_val = raw_meta.get("unit_convention")
        gm_val = raw_meta.get("geometry")
        if verify_meta:
            if sr_val is not None and (not isinstance(sr_val, str) or not sr_val.strip()):
                raise ValueError(f"Invalid source_repo in sidecar: {meta_path}")
            if gs_val is not None and (not isinstance(gs_val, str) or not _HEX40_RE.match(gs_val)):
                raise ValueError(f"Invalid git_sha in sidecar: {meta_path}")
            if uc_val is not None and (not isinstance(uc_val, str) or not uc_val.strip()):
                raise ValueError(f"Invalid unit_convention in sidecar: {meta_path}")
            if gm_val is not None and (not isinstance(gm_val, str) or not gm_val.strip()):
                raise ValueError(f"Invalid geometry in sidecar: {meta_path}")
        source_repo = str(sr_val) if isinstance(sr_val, str) else None
        source_git_sha = str(gs_val) if isinstance(gs_val, str) else None
        unit_conv = str(uc_val) if isinstance(uc_val, str) else None
        geom = str(gm_val) if isinstance(gm_val, str) else None

    source_mode: Literal["canonical_export", "custom_file"] = (
        "canonical_export"
        if (is_canonical_hash and verify_meta and meta_is_canonical)
        else "custom_file"
    )

    rows: list[ExternalSusceptibilityAnchor] = []
    header: list[str] | None = None
    for raw_line in raw_bytes.decode("utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if header is None:
            header = parts
            continue
        rec = dict(zip(header, parts, strict=True))
        rows.append(
            ExternalSusceptibilityAnchor(
                int(rec["N_sites"]),
                int(rec["nx"]),
                int(rec["ny"]),
                int(rec["div3"]),
                int(rec["g0"]),
                float(rec["energy_per_site"]),
                float(rec["first_gap"]),
                float(rec["chi_iso_111"]),
                float(rec["chi_adiab_111"]),
                float(rec["chi_iso_111_spin_half"]),
                float(rec["chi_adiab_111_spin_half"]),
                float(rec["w111_min_eig"]),
                float(rec["w111_max_eig"]),
                rec["method"],
                source_sha256=actual_sha256,
                source_mode=source_mode,
                source_path=str(path),
                source_repo=source_repo,
                source_git_sha=source_git_sha,
                unit_convention=unit_conv,
                geometry=geom,
            )
        )
    if not rows:
        raise ValueError(f"Susceptibility anchor file contains no data rows: {path}")
    return tuple(rows)


__all__ = [
    "DEFAULT_CHI_EXPORT_REL_PATH",
    "KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA",
    "KITAEV_NUMERICS_CHI_EXPORT_SHA256",
    "KITAEV_NUMERICS_CHI_GEOMETRY",
    "KITAEV_NUMERICS_CHI_SOURCE_REPO",
    "KITAEV_NUMERICS_CHI_UNIT_CONVENTION",
    "ExternalSusceptibilityAnchor",
    "default_external_chi_export_path",
    "load_kitaev_numerics_chi_anchors",
]
