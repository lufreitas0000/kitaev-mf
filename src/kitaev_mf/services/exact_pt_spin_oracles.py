"""Finite-torus exact spin-ED oracles & `kitaev-numerics#31` susceptibility anchors (Track F4-02).

Provides:
1. Standard Pauli Zeeman matrix `V = -sum_i (h_x sigma^x + h_y sigma^y + h_z sigma^z)` fixing
   `W001-FND-05` (`V_y = -sigma_y` on 1 spin).
2. Exact `2^N` spin-Hilbert Kitaev Hamiltonian `H_K`, commuting plaquette operators `{W_p}`,
   and joint flux-free projector `P_ff = prod_p (I + W_p) / 2` (`W001-FND-03`).
3. Fast sparse `P_0`-deflated real-split CG zero-field susceptibility oracle (`N <= 12`)
   cross-checked against `kitaev-numerics#31` (`zero_field_susceptibility_n8_n12_n18.dat`).
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Sequence
from dataclasses import dataclass
from math import sqrt
from pathlib import Path
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, cg, eigsh

from kitaev_mf.services.gutzwiller_projection import torus_bonds, torus_plaquettes

KITAEV_NUMERICS_CHI_EXPORT_SHA256 = (
    "ddfa082714e5409f40eb21cc3144a8cb5fc07dfc5f4f3ab7bf9be60cd6f92c9c"
)
KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA = "7df0f77177a1c224f1973cd095b15357af616fc0"


@dataclass(frozen=True, slots=True)
class SpinEDSusceptibilityOracle:
    """Exact finite-torus spin-ED ground manifold and zero-field susceptibility tensor."""

    nx: int
    ny: int
    n_sites: int
    e0: float
    e0_per_site: float
    g0: int
    first_gap: float
    chi_iso_111: float
    chi_adiab_111: float
    chi_iso_axes: tuple[float, float, float]
    chi_adiab_axes: tuple[float, float, float]
    w111_eigs: NDArray[np.float64]
    pvp_norm: float
    max_cg_residual: float
    e_p_ff_min: float | None = None
    e_q_flux_min: float | None = None
    delta_flux: float | None = None


@dataclass(frozen=True, slots=True)
class ExternalSusceptibilityAnchor:
    """Pinned `kitaev-numerics#31` exact static susceptibility anchor (Pauli K=-1, [111])."""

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
    source_sha256: str = KITAEV_NUMERICS_CHI_EXPORT_SHA256
    source_mode: Literal["packaged_snapshot", "canonical_export", "custom_file"] = (
        "packaged_snapshot"
    )
    source_path: str | None = None


KITAEV_NUMERICS_CHI_ANCHORS: tuple[ExternalSusceptibilityAnchor, ...] = (
    ExternalSusceptibilityAnchor(
        8,
        2,
        2,
        0,
        1,
        -0.866025403784,
        0.4560672753,
        2.154700538379,
        2.154700538379,
        0.538675134595,
        0.538675134595,
        2.1547005384,
        2.1547005384,
        "dense_eigh",
    ),
    ExternalSusceptibilityAnchor(
        12,
        2,
        3,
        0,
        4,
        -0.816690225020,
        0.4291672597,
        2.885769132372,
        3.457647640264,
        0.721442283093,
        0.864411910066,
        2.6951429631,
        3.4576476403,
        "dense_eigh",
    ),
    ExternalSusceptibilityAnchor(
        18,
        3,
        3,
        1,
        3,
        -0.793972367896,
        0.2168642461,
        3.343038701081,
        3.343038701081,
        0.835759675270,
        0.835759675270,
        3.3430387011,
        3.3430387011,
        "p0_deflated_lanczos_cg",
    ),
)


def build_standard_spin_zeeman_operator(
    n_sites: int, h_vec: Sequence[float]
) -> NDArray[np.complex128]:
    """Assemble dense Pauli Zeeman `V = -sum_i (h_x sigma^x + h_y sigma^y + h_z sigma^z)` (`W001-FND-05`)."""
    if n_sites < 1 or n_sites > 10 or len(h_vec) != 3:
        raise ValueError(f"Expected 1 <= n_sites <= 10 and 3-vector h_vec, got {n_sites}, {h_vec}")
    hx, hy, hz = float(h_vec[0]), float(h_vec[1]), float(h_vec[2])
    dim = 1 << n_sites
    idx = np.arange(dim, dtype=np.int32)
    sz = [np.where((idx >> s) & 1, -1.0, 1.0) for s in range(n_sites)]
    v_mat = np.zeros((dim, dim), dtype=np.complex128)
    for s in range(n_sites):
        if hz != 0.0:
            v_mat[idx, idx] -= hz * sz[s]
        if hx != 0.0:
            v_mat[idx ^ (1 << s), idx] -= hx
        if hy != 0.0:
            v_mat[idx ^ (1 << s), idx] -= hy * (1.0j * sz[s])
    return v_mat


def _build_sparse_torus_kitaev(nx: int, ny: int, k_val: float) -> csr_matrix:
    n_sites = 2 * nx * ny
    dim = 1 << n_sites
    idx = np.arange(dim, dtype=np.int32)
    sz = [np.where((idx >> s) & 1, -1.0, 1.0) for s in range(n_sites)]
    rows, cols, data = [idx], [idx], []
    diag = np.zeros(dim, dtype=np.float64)
    for u, v, ax in torus_bonds(nx, ny):
        if ax == "z":
            diag -= k_val * sz[u] * sz[v]
        elif ax == "x":
            rows.append(idx ^ (1 << u) ^ (1 << v))
            cols.append(idx)
            data.append(np.full(dim, -k_val, dtype=np.float64))
        else:
            rows.append(idx ^ (1 << u) ^ (1 << v))
            cols.append(idx)
            data.append((k_val * sz[u] * sz[v]).astype(np.float64))
    data.insert(0, diag)
    return csr_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(dim, dim),
    )


def build_torus_spin_hamiltonian_and_plaquettes(
    nx: int, ny: int, *, K: float = 1.0
) -> tuple[NDArray[np.complex128], list[NDArray[np.complex128]]]:
    """Assemble dense `2^N` spin Kitaev Hamiltonian `H_K` and commuting plaquettes `{W_p}`."""
    n_sites = 2 * nx * ny
    if n_sites > 10:
        raise ValueError(f"Dense spin Hamiltonian bounded to N <= 10, got N={n_sites}")
    h_mat = _build_sparse_torus_kitaev(nx, ny, abs(float(K))).toarray().astype(np.complex128)
    dim = 1 << n_sites
    idx = np.arange(dim, dtype=np.int32)
    sz = [np.where((idx >> s) & 1, -1.0, 1.0) for s in range(n_sites)]
    plaqs: list[NDArray[np.complex128]] = []
    for factors in torus_plaquettes(nx, ny):
        w_op = np.zeros((dim, dim), dtype=np.complex128)
        flip, ph = 0, np.ones(dim, dtype=np.complex128)
        for site, ax in factors:
            if ax == "z":
                ph = ph * sz[site]
            elif ax == "x":
                flip ^= 1 << site
            else:
                flip ^= 1 << site
                ph = ph * (1.0j * sz[site])
        w_op[idx ^ flip, idx] = ph
        plaqs.append(w_op)
    return h_mat, plaqs


def build_joint_flux_free_projector(
    plaquettes: Sequence[NDArray[np.complex128]],
) -> NDArray[np.complex128]:
    """Construct exact joint flux-free projector `P_ff = prod_p (I + W_p) / 2`."""
    if not plaquettes:
        raise ValueError("At least one plaquette operator is required")
    eye_d = np.eye(plaquettes[0].shape[0], dtype=np.complex128)
    p_ff = eye_d.copy()
    for w_op in plaquettes:
        p_ff = p_ff @ (0.5 * (eye_d + w_op))
    return np.asarray(0.5 * (p_ff + p_ff.conj().T), dtype=np.complex128)


def compute_exact_spin_ed_susceptibility_oracle(
    nx: int, ny: int, *, K: float = 1.0, seed: int = 17
) -> SpinEDSusceptibilityOracle:
    """Compute exact zero-field spin-ED susceptibility `W_{mm'}^{ab}` on `(nx, ny)` (`N <= 12`)."""
    n_sites = 2 * nx * ny
    if n_sites > 12:
        raise ValueError(f"Local spin-ED oracle bounded to N <= 12, got N={n_sites}")
    dim = 1 << n_sites
    idx = np.arange(dim, dtype=np.int32)
    sz = [np.where((idx >> s) & 1, -1.0, 1.0) for s in range(n_sites)]
    k_val = abs(float(K))
    h_sp = _build_sparse_torus_kitaev(nx, ny, k_val)
    flip_rows = np.concatenate([idx ^ (1 << s) for s in range(n_sites)])
    flip_cols = np.tile(idx, n_sites)
    m_ops: dict[str, csr_matrix] = {
        "z": csr_matrix((sum(sz), (idx, idx)), shape=(dim, dim)),
        "x": csr_matrix(
            (np.ones(n_sites * dim, dtype=np.float64), (flip_rows, flip_cols)), shape=(dim, dim)
        ),
        "y": csr_matrix(
            (
                np.concatenate([(1.0j * sz[s]).astype(np.complex128) for s in range(n_sites)]),
                (flip_rows, flip_cols),
            ),
            shape=(dim, dim),
        ),
    }
    m_ops["111"] = (m_ops["x"] + m_ops["y"] + m_ops["z"]) / sqrt(3.0)

    if dim <= 256:
        ev_all, ec_all = np.linalg.eigh(h_sp.toarray())
        evals, evecs = ev_all[:12], ec_all[:, :12]
    else:
        ev_r, ec_r = eigsh(
            h_sp,
            k=12,
            which="SA",
            tol=1e-14,
            ncv=50,
            v0=np.random.default_rng(seed).normal(size=dim),
        )
        order = np.argsort(ev_r)
        evals = np.asarray(ev_r[order], dtype=np.float64)
        evecs = np.asarray(ec_r[:, order], dtype=np.float64)

    e0 = float(evals[0])
    g0 = int(np.sum(np.abs(evals - e0) < 1e-9))
    v0 = np.asarray(evecs[:, :g0], dtype=np.float64)
    pvp_norm = float(np.max(np.abs(v0.T @ (m_ops["111"] @ v0))))

    def _matvec(x: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.asarray((h_sp @ x) - e0 * x + v0 @ (v0.T @ x), dtype=np.float64)

    a_op = LinearOperator((dim, dim), matvec=_matvec, dtype=np.float64)
    max_res = 0.0

    def _eval_w(op: csr_matrix) -> NDArray[np.float64]:
        nonlocal max_res
        rhs = [
            np.asarray(op @ v0[:, m] - v0 @ (v0.T @ (op @ v0[:, m])), dtype=np.complex128)
            for m in range(g0)
        ]
        w_mat = np.zeros((g0, g0), dtype=np.complex128)
        for m in range(g0):
            rr = np.ascontiguousarray(np.real(rhs[m]), dtype=np.float64)
            ri = np.ascontiguousarray(np.imag(rhs[m]), dtype=np.float64)
            sr, ir = cg(a_op, rr, rtol=1e-14, atol=0.0, maxiter=500)
            si, ii = cg(a_op, ri, rtol=1e-14, atol=0.0, maxiter=500)
            if ir != 0 or ii != 0:
                raise RuntimeError(f"Deflated CG did not converge: info=({ir}, {ii})")
            max_res = max(
                max_res,
                float(np.linalg.norm(_matvec(sr) - rr)),
                float(np.linalg.norm(_matvec(si) - ri)),
            )
            sol = (sr + 1.0j * si) - v0 @ (v0.T @ (sr + 1.0j * si))
            for mp_i in range(g0):
                w_mat[mp_i, m] = (2.0 / float(n_sites)) * np.vdot(rhs[mp_i], sol)
        return np.asarray(np.linalg.eigvalsh(0.5 * (w_mat + w_mat.conj().T)), dtype=np.float64)

    w_x, w_y, w_z, w_111 = (
        _eval_w(m_ops["x"]),
        _eval_w(m_ops["y"]),
        _eval_w(m_ops["z"]),
        _eval_w(m_ops["111"]),
    )
    e_p_ff = e_q_flux = d_flux = None
    if n_sites <= 8:
        h_d, plaqs = build_torus_spin_hamiltonian_and_plaquettes(nx, ny, K=k_val)
        p_ff = build_joint_flux_free_projector(plaqs)
        pe, pv = np.linalg.eigh(p_ff)
        vp, vq = pv[:, pe > 0.5], pv[:, pe <= 0.5]
        e_p_ff = float(np.linalg.eigvalsh(vp.conj().T @ h_d @ vp)[0])
        e_q_flux = float(np.linalg.eigvalsh(vq.conj().T @ h_d @ vq)[0])
        d_flux = e_q_flux - e_p_ff

    return SpinEDSusceptibilityOracle(
        nx=nx,
        ny=ny,
        n_sites=n_sites,
        e0=e0,
        e0_per_site=e0 / float(n_sites),
        g0=g0,
        first_gap=float(evals[g0] - e0),
        chi_iso_111=float(np.mean(w_111)),
        chi_adiab_111=float(np.max(w_111)),
        chi_iso_axes=(float(np.mean(w_x)), float(np.mean(w_y)), float(np.mean(w_z))),
        chi_adiab_axes=(float(np.max(w_x)), float(np.max(w_y)), float(np.max(w_z))),
        w111_eigs=w_111,
        pvp_norm=pvp_norm,
        max_cg_residual=max_res,
        e_p_ff_min=e_p_ff,
        e_q_flux_min=e_q_flux,
        delta_flux=d_flux,
    )


def load_kitaev_numerics_chi_anchors(
    dat_path: str | Path | None = None,
    *,
    require_canonical_hash: bool = True,
    verify_meta: bool = True,
) -> tuple[ExternalSusceptibilityAnchor, ...]:
    """Load `kitaev-numerics#31` static susceptibility anchors from `.dat` or packaged snapshot.

    When ``dat_path is None``, returns the packaged ``KITAEV_NUMERICS_CHI_ANCHORS`` snapshot
    with ``source_mode="packaged_snapshot"``. When ``dat_path`` is explicitly provided:
    - missing files raise ``FileNotFoundError`` (never silently falling back to packaged values);
    - the actual file SHA-256 is computed and verified against a sibling ``.meta.json`` when
      ``verify_meta=True`` and the sidecar exists;
    - ``require_canonical_hash=True`` (default) rejects any digest other than
      ``KITAEV_NUMERICS_CHI_EXPORT_SHA256`` with ``ValueError``;
    - when ``require_canonical_hash=False`` is passed intentionally for custom data, returned rows
      carry the file's actual ``source_sha256``, ``source_mode="custom_file"`` (or
      ``"canonical_export"`` if it matches), and ``source_path=str(path)``.
    """
    if dat_path is None:
        return KITAEV_NUMERICS_CHI_ANCHORS
    path = Path(dat_path)
    if not path.is_file():
        raise FileNotFoundError(f"Requested susceptibility anchor file not found: {path}")

    raw_bytes = path.read_bytes()
    actual_sha256 = hashlib.sha256(raw_bytes).hexdigest()

    if verify_meta:
        meta_path = path.with_suffix(".meta.json")
        if meta_path.is_file():
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            if not isinstance(meta, dict) or not isinstance(meta.get("sha256"), str):
                raise ValueError(f"Invalid susceptibility metadata sidecar: {meta_path}")
            if meta["sha256"] != actual_sha256:
                raise ValueError(
                    f"Metadata SHA-256 mismatch for {path}: "
                    f"meta={meta['sha256']} actual={actual_sha256}"
                )

    is_canonical = actual_sha256 == KITAEV_NUMERICS_CHI_EXPORT_SHA256
    if require_canonical_hash and not is_canonical:
        raise ValueError(
            f"Susceptibility anchor SHA-256 mismatch for {path}: "
            f"actual={actual_sha256} expected={KITAEV_NUMERICS_CHI_EXPORT_SHA256}"
        )

    source_mode: Literal["canonical_export", "custom_file"] = (
        "canonical_export" if is_canonical else "custom_file"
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
            )
        )
    if not rows:
        raise ValueError(f"Susceptibility anchor file contains no data rows: {path}")
    return tuple(rows)
