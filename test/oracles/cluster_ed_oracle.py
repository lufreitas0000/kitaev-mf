"""Track F3B-02: Finite periodic honeycomb cluster geometries and exact spin-ED oracle (N <= 12).

Provides matched periodic cluster graphs (``torus_2x2_N8``, ``torus_2x3_N12``, ``sqrt3_6site_N6``),
exact spin-space expectation evaluator in the right-handed Thouless Pauli basis, dense/Lanczos
exact diagonalization (verified to <= 1e-12 against ``kitaev-numerics`` and Kronecker ED), and
physical covariance order classification (preventing seed-history mislabeling).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from scipy.sparse.linalg import LinearOperator, eigsh

from kitaev_mf.domain.constants import N_MATRICES
from kitaev_mf.domain.lattice import make_honeycomb_6site_sqrt3
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.services.gutzwiller_diagnostics import (
    compute_gaussian_physical_weight_pfaffian,
    extract_onsite_blocks,
)
from kitaev_mf.services.gutzwiller_projection import torus_site

ClusterOrderLabel = Literal[
    "qsl",
    "dimer_vbs_physical",
    "dimer_ghost_w0",
    "kekule_bond",
    "fm",
    "neel",
    "stripy",
    "zigzag",
    "120deg",
    "noncollinear",
]


@dataclass(frozen=True, slots=True)
class ClusterBond:
    """Directed nearest-neighbor bond on a finite periodic honeycomb cluster."""

    site_i: int
    site_j: int
    bond_type: int
    wrap_x: int
    wrap_y: int


@dataclass(frozen=True, slots=True)
class PeriodicSpinCluster:
    """Finite periodic honeycomb cluster for matched exact spin-ED and Gutzwiller projection."""

    name: str
    n_sites: int
    bonds: tuple[ClusterBond, ...]
    sublattice_parity: tuple[int, ...]
    stripe_parity: tuple[int, ...] | None = None
    sqrt3_coset: tuple[int, ...] | None = None
    nx: int = 0
    ny: int = 0
    plaquette0_bond_indices: tuple[int, ...] | None = None


@dataclass(frozen=True, slots=True)
class ClusterEDResult:
    """Exact many-body spin-space ground-state observables on a finite periodic cluster."""

    cluster_name: str
    n_sites: int
    e_ed_per_site: float
    spectral_gap: float
    magnetization_vec: NDArray[np.float64]
    mean_bond_corr: float


def make_torus_spin_cluster(nx: int, ny: int) -> PeriodicSpinCluster:
    """Build periodic ``(nx, ny)`` honeycomb torus matching ``kitaev-numerics`` site/bond ordering."""
    n_sites = 2 * nx * ny
    bonds: list[ClusterBond] = []
    sub_par = [0] * n_sites
    st_par = [0] * n_sites
    for x in range(nx):
        for y in range(ny):
            sa = torus_site(nx, ny, x, y, 0)
            sb = torus_site(nx, ny, x, y, 1)
            sub_par[sa], sub_par[sb] = 0, 1
            p_x = x % 2
            st_par[sa], st_par[sb] = p_x, p_x
            bonds.append(ClusterBond(sa, sb, 3, 0, 0))
            bonds.append(
                ClusterBond(sa, torus_site(nx, ny, x + 1, y, 1), 1, 1 if x == nx - 1 else 0, 0)
            )
            bonds.append(
                ClusterBond(sa, torus_site(nx, ny, x, y + 1, 1), 2, 0, 1 if y == ny - 1 else 0)
            )
    return PeriodicSpinCluster(
        name=f"torus_{nx}x{ny}_N{n_sites}",
        n_sites=n_sites,
        bonds=tuple(bonds),
        sublattice_parity=tuple(sub_par),
        stripe_parity=tuple(st_par) if nx % 2 == 0 else None,
        sqrt3_coset=None,
        nx=nx,
        ny=ny,
    )


def make_sqrt3_6site_spin_cluster() -> PeriodicSpinCluster:
    """Build exact 6-site periodic sqrt(3)xsqrt(3) honeycomb cluster (accommodates Gamma, K, K')."""
    cell = make_honeycomb_6site_sqrt3()
    bonds = tuple(
        ClusterBond(
            site_i=b.sublattice_i,
            site_j=b.sublattice_j,
            bond_type=b.bond_type,
            wrap_x=abs(b.cell_offset[0]) % 2,
            wrap_y=abs(b.cell_offset[1]) % 2,
        )
        for b in cell.bonds
    )
    return PeriodicSpinCluster(
        name="sqrt3_6site_N6",
        n_sites=6,
        bonds=bonds,
        sublattice_parity=(0, 1, 0, 1, 0, 1),
        stripe_parity=None,
        sqrt3_coset=(0, 0, 1, 1, 2, 2),
        nx=0,
        ny=0,
        plaquette0_bond_indices=tuple(int(i) for i in cell.plaquettes[0].bond_indices),
    )


def _apply_pauli_vec(
    vec: NDArray[np.complex128],
    idx: NDArray[np.int32],
    sx: list[NDArray[np.float64]],
    py_ph: list[NDArray[np.complex128]],
    site: int,
    comp: int,
) -> NDArray[np.complex128]:
    """Apply Pauli operator ``comp in {0:x, 1:y, 2:z}`` in the right-handed Thouless basis."""
    if comp == 0:
        return np.asarray(sx[site] * vec, dtype=np.complex128)
    flipped = vec[idx ^ (1 << site)]
    if comp == 2:
        return np.asarray(flipped, dtype=np.complex128)
    return np.asarray(py_ph[site] * flipped, dtype=np.complex128)


def evaluate_cluster_spin_energy(
    cluster: PeriodicSpinCluster,
    params: ModelParameters,
    psi: NDArray[np.complex128],
) -> float:
    """Evaluate exact physical spin energy per site ``<psi|H|psi> / N`` on ``cluster``."""
    n_sites = cluster.n_sites
    dim = 1 << n_sites
    idx = np.arange(dim, dtype=np.int32)
    sx = [np.where((idx >> s) & 1, 1.0, -1.0) for s in range(n_sites)]
    py_ph = [np.where((idx >> s) & 1, 1.0j, -1.0j) for s in range(n_sites)]

    e_tot = 0.0
    for bond in cluster.bonds:
        j_mat = params.exchange_matrix(bond.bond_type)
        for a in range(3):
            for b in range(3):
                j_v = float(j_mat[a, b])
                if j_v != 0.0:
                    w_vec = _apply_pauli_vec(
                        _apply_pauli_vec(psi, idx, sx, py_ph, bond.site_j, b),
                        idx,
                        sx,
                        py_ph,
                        bond.site_i,
                        a,
                    )
                    e_tot += j_v * float(np.vdot(psi, w_vec).real)

    h_vec = params.h_vec
    for s in range(n_sites):
        for a in range(3):
            if h_vec[a] != 0.0:
                w_vec = _apply_pauli_vec(psi, idx, sx, py_ph, s, a)
                e_tot -= float(h_vec[a]) * float(np.vdot(psi, w_vec).real)
    return float(e_tot / float(n_sites))


def solve_cluster_exact_ed(
    cluster: PeriodicSpinCluster,
    params: ModelParameters,
) -> ClusterEDResult:
    """Compute exact ground-state energy, spectral gap, and observables on ``cluster`` (N <= 12)."""
    n_sites = cluster.n_sites
    if n_sites > 12:
        raise ValueError(f"Exact spin-ED oracle bounded to N <= 12, got N={n_sites}")
    dim = 1 << n_sites
    idx = np.arange(dim, dtype=np.int32)
    sx = [np.where((idx >> s) & 1, 1.0, -1.0) for s in range(n_sites)]
    py_ph = [np.where((idx >> s) & 1, 1.0j, -1.0j) for s in range(n_sites)]

    bond_terms: list[tuple[int, int, int, int, float]] = []
    for bond in cluster.bonds:
        j_mat = params.exchange_matrix(bond.bond_type)
        for a in range(3):
            for b in range(3):
                j_v = float(j_mat[a, b])
                if j_v != 0.0:
                    bond_terms.append((bond.site_i, bond.site_j, a, b, j_v))
    h_vec = params.h_vec
    field_terms = [
        (s, a, -float(h_vec[a])) for s in range(n_sites) for a in range(3) if h_vec[a] != 0.0
    ]

    if n_sites <= 8:
        h_mat = np.zeros((dim, dim), dtype=np.complex128)
        for si, sj, a, b, j_v in bond_terms:
            if a == 0 and b == 0:
                h_mat[idx, idx] += j_v * (sx[si] * sx[sj])
            else:
                phase = np.ones(dim, dtype=np.complex128) * j_v
                dst = idx.copy()
                for site_k, comp_k in ((sj, b), (si, a)):
                    if comp_k == 0:
                        phase *= np.where((dst >> site_k) & 1, 1.0, -1.0)
                    elif comp_k == 2:
                        dst = dst ^ (1 << site_k)
                    else:
                        dst = dst ^ (1 << site_k)
                        phase *= np.where((dst >> site_k) & 1, 1.0j, -1.0j)
                h_mat[dst, idx] += phase
        for s, a, coeff in field_terms:
            if a == 0:
                h_mat[idx, idx] += coeff * sx[s]
            elif a == 2:
                h_mat[idx ^ (1 << s), idx] += coeff
            else:
                dst = idx ^ (1 << s)
                h_mat[dst, idx] += coeff * np.where((dst >> s) & 1, 1.0j, -1.0j)
        h_mat = 0.5 * (h_mat + h_mat.conj().T)
        evals, evecs = np.linalg.eigh(h_mat)
        e0 = float(evals[0])
        gap = float(evals[1] - evals[0]) if evals.size > 1 else 0.0
        psi0 = np.asarray(evecs[:, 0], dtype=np.complex128)
    else:

        def _matvec(v: NDArray[np.complex128]) -> NDArray[np.complex128]:
            vec = np.asarray(v, dtype=np.complex128)
            out = np.zeros(dim, dtype=np.complex128)
            for si, sj, a, b, j_v in bond_terms:
                out += j_v * _apply_pauli_vec(
                    _apply_pauli_vec(vec, idx, sx, py_ph, sj, b), idx, sx, py_ph, si, a
                )
            for s, a, coeff in field_terms:
                out += coeff * _apply_pauli_vec(vec, idx, sx, py_ph, s, a)
            return out

        op = LinearOperator((dim, dim), matvec=_matvec, dtype=np.complex128)
        v0 = np.random.default_rng(42).standard_normal(dim) + 1.0j * np.random.default_rng(
            43
        ).standard_normal(dim)
        evals, evecs = eigsh(op, k=2, which="SA", tol=1e-12, v0=v0)
        order = np.argsort(evals.real)
        e0 = float(evals[order[0]].real)
        gap = float(evals[order[1]].real - e0)
        psi0 = np.asarray(evecs[:, order[0]], dtype=np.complex128)

    mag = np.zeros(3, dtype=np.float64)
    for s in range(n_sites):
        for a in range(3):
            mag[a] += float(np.vdot(psi0, _apply_pauli_vec(psi0, idx, sx, py_ph, s, a)).real)
    mag /= float(n_sites)

    bond_corrs: list[float] = []
    for bond in cluster.bonds:
        c_idx = bond.bond_type - 1
        w_vec = _apply_pauli_vec(
            _apply_pauli_vec(psi0, idx, sx, py_ph, bond.site_j, c_idx),
            idx,
            sx,
            py_ph,
            bond.site_i,
            c_idx,
        )
        bond_corrs.append(float(np.vdot(psi0, w_vec).real))

    return ClusterEDResult(
        cluster_name=cluster.name,
        n_sites=n_sites,
        e_ed_per_site=float(e0 / float(n_sites)),
        spectral_gap=gap,
        magnetization_vec=mag,
        mean_bond_corr=float(np.mean(bond_corrs)),
    )


def classify_cluster_covariance_order(
    cluster: PeriodicSpinCluster,
    omega: NDArray[np.float64],
    *,
    mag_tol: float = 1e-2,
) -> ClusterOrderLabel:
    """Classify physical order of a converged finite-cluster Gaussian covariance ``omega``."""
    v_blocks = extract_onsite_blocks(omega)
    n_sites = cluster.n_sites
    sigma_mag = np.zeros((n_sites, 3), dtype=np.float64)
    for s in range(n_sites):
        for a in (1, 2, 3):
            sigma_mag[s, a - 1] = 0.5 * float(np.trace(v_blocks[s].T @ N_MATRICES[a]))
    norms = np.linalg.norm(sigma_mag, axis=1)
    max_mag = float(np.max(norms))

    bond_norms = np.array(
        [
            float(
                np.linalg.norm(
                    omega[4 * b.site_i : 4 * b.site_i + 4, 4 * b.site_j : 4 * b.site_j + 4]
                )
            )
            for b in cluster.bonds
        ],
        dtype=np.float64,
    )
    max_bn = float(np.max(bond_norms))
    min_bn = float(np.min(bond_norms))
    # Measure translational-symmetry breaking within identical bond types (immune to bc_twist anisotropy)
    within_spread = 0.0
    for bt in (1, 2, 3):
        bt_vals = [
            float(bond_norms[idx_b]) for idx_b, b in enumerate(cluster.bonds) if b.bond_type == bt
        ]
        if bt_vals and max(bt_vals) > 1e-8:
            within_spread = max(
                within_spread, (max(bt_vals) - min(bt_vals)) / max(1e-12, float(np.mean(bt_vals)))
            )

    if max_mag < mag_tol:
        if max_bn > 1.5 and min_bn < 1e-2:
            b_idx = int(np.argmax(bond_norms))
            b_s = cluster.bonds[b_idx]
            om2 = np.zeros((8, 8), dtype=np.float64)
            u_b = omega[4 * b_s.site_i : 4 * b_s.site_i + 4, 4 * b_s.site_j : 4 * b_s.site_j + 4]
            om2[:4, :4] = v_blocks[b_s.site_i]
            om2[4:, 4:] = v_blocks[b_s.site_j]
            om2[:4, 4:] = u_b
            om2[4:, :4] = -u_b.T
            w2 = compute_gaussian_physical_weight_pfaffian(om2)
            return "dimer_ghost_w0" if w2 <= 1e-14 else "dimer_vbs_physical"
        return "kekule_bond" if within_spread > 1e-2 else "qsl"

    bond_dots: dict[int, list[float]] = {1: [], 2: [], 3: []}
    for b in cluster.bonds:
        denom = max(1e-12, float(norms[b.site_i] * norms[b.site_j]))
        bond_dots[b.bond_type].append(
            float(np.dot(sigma_mag[b.site_i], sigma_mag[b.site_j]) / denom)
        )
    means = [float(np.mean(bond_dots[bt])) for bt in (1, 2, 3)]
    n_pos = sum(1 for m in means if m > 0.5)
    n_neg = sum(1 for m in means if m < -0.5)
    if n_pos == 3:
        # Consistent with HC-02 KMF-2: distinguish field-polarized entangled QSL from factorized FM
        if float(np.mean(bond_norms)) >= 0.25 and float(np.mean(norms)) < 0.85:
            return "kekule_bond" if within_spread > 1e-2 else "qsl"
        return "fm"
    if n_neg == 3:
        return "neel"
    if n_pos == 1 and n_neg == 2:
        return "stripy"
    if n_pos == 2 and n_neg == 1:
        return "zigzag"
    unit_spins = sigma_mag / np.maximum(norms[:, None], 1e-12)
    dots = unit_spins @ unit_spins.T
    off_diag = dots[~np.eye(n_sites, dtype=bool)]
    net_pol = float(np.linalg.norm(np.mean(unit_spins, axis=0)))
    svals = np.linalg.svd(unit_spins, compute_uv=False)
    is_coplanar = bool(svals.size < 3 or float(svals[2]) < 0.15 * max(float(svals[0]), 1e-12))
    frac_120 = float(np.mean(np.abs(np.abs(off_diag) - 0.5) < 0.15)) if off_diag.size > 0 else 0.0
    if (
        n_sites >= 6
        and n_sites % 3 == 0
        and float(np.min(norms)) > mag_tol
        and net_pol < 0.25
        and is_coplanar
        and frac_120 >= 0.50
    ):
        return "120deg"
    return "noncollinear"


__all__ = [
    "ClusterBond",
    "ClusterEDResult",
    "ClusterOrderLabel",
    "PeriodicSpinCluster",
    "classify_cluster_covariance_order",
    "evaluate_cluster_spin_energy",
    "make_sqrt3_6site_spin_cluster",
    "make_torus_spin_cluster",
    "solve_cluster_exact_ed",
]
