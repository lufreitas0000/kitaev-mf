"""Physical projection weight, local leakage, #29 A05 Zeeman absorption, and PAV/VAP oracles.

Implements Track F3A-02 (`kitaev-mf#27` F0-F2 + `#29` A05):
1. Exact local gauge-leakage certificate ``ell_j = 1/2 - 2|m_j|^2 + 2|q_j|^2`` and Casimir
   ``<C_j> = (3/4) ell_j`` across arbitrary pure or mixed Gaussian states.
2. Exact finite-Fock (``2^{2N}``, N <= 4) and Pfaffian subset-sum physical weight
   ``w = <Phi|P_G|Phi>`` oracles with explicit zero-weight guard (``w <= 1e-14``) and
   singular-chart vs genuinely-zero-weight diagnostics.
3. Explicit ``eta`` / general-``C`` spin-lift interface, projected-equivalence verification,
   and exact Heisenberg dimer zero-weight counterexamples (``N = 2`` odd parity and
   ``N = 4`` 2-copy even parity).
4. Re-exports `#29 A05` Zeeman-absorption and matched-parent PAV vs VAP helpers from
   ``zeeman_and_pav_oracles.py``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import NDArray

from kitaev_mf.domain.qsl_bridge import (
    CARTESIAN_AXES,
    SO4_L,
    SO4_R,
    MajoranaBasis,
    conjugate_multisite_p0,
)
from kitaev_mf.services.canonical_skew import canonical_skew_schur
from kitaev_mf.services.gutzwiller_diagnostics import (
    LocalGaugeLeakageCertificate,
    ZeroPhysicalWeightError,
    complex_pfaffian,
    compute_gaussian_physical_weight_pfaffian,
    compute_local_gauge_leakage,
    compute_thouless_physical_weight,
    extract_onsite_blocks,
    spin_lift_matrix,
)
from kitaev_mf.services.gutzwiller_projection import build_thouless_data
from kitaev_mf.services.zeeman_and_pav_oracles import (
    ClusterBranchComparison,
    GeneralLiftSolveResult,
    MatchedPAVVAPResult,
    MultiplierMode,
    ZeemanAbsorptionResult,
    compare_matched_pav_vs_vap,
    compute_general_lift_gaussian_energy,
    evaluate_exact_projected_energy_general,
    solve_general_lift_scmft,
    verify_zeeman_absorption_a05,
)

ProjectionStatus = Literal["physical", "zero_physical_weight", "singular_thouless_chart"]


@dataclass(frozen=True, slots=True)
class FockProjectionOracleResult:
    """Exact 2^{2N} finite-Fock physical projection diagnostics for a Gaussian covariance."""

    n_sites: int
    weight_fock: float
    site_d_expect: NDArray[np.float64]
    total_parity_expect: float
    site_casimir: NDArray[np.float64]
    max_gauge_first_moment: float
    unprojected_energy: float | None = None
    projected_energy: float | None = None


@dataclass(frozen=True, slots=True)
class PhysicalWeightReport:
    """Triple-oracle (Pfaffian subset-sum, finite-Fock, Thouless) physical weight report."""

    n_sites: int
    weight_pfaffian: float
    weight_fock: float | None
    weight_thouless: float | None
    total_parity_expect: float
    is_physical: bool
    status: ProjectionStatus
    local_leakage: LocalGaugeLeakageCertificate
    fock_vs_pfaffian_diff: float | None
    thouless_vs_pfaffian_diff: float | None


@dataclass(frozen=True, slots=True)
class HeisenbergDimerCounterexample:
    """Exact Heisenberg dimer zero-weight counterexample (N=2 odd parity or N=4 even parity)."""

    n_copies: int
    n_sites: int
    j_coupling: float
    e_phys_min: float
    e_unproj_eta_minus1: float
    e_unproj_eta_zero: float
    e_unproj_eta_plus1: float
    max_gauge_first_moment: float
    total_casimir: float
    dimer_parity_product: float
    total_parity_expect: float
    weight_fock: float
    weight_pfaffian: float
    zero_weight_guard_triggered: bool


def build_fock_majorana_operators(n_sites: int) -> tuple[NDArray[np.complex128], ...]:
    """Construct exact 4N Jordan-Wigner Majorana matrices of dimension 2^{2N} (N <= 4)."""
    if n_sites < 1 or n_sites > 4:
        raise ValueError(f"Full 2^(2N) Fock oracle supports 1 <= N <= 4, got N={n_sites}")
    n_jw = 2 * n_sites
    i2 = np.eye(2, dtype=np.complex128)
    px = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    py = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    pz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    majs: list[NDArray[np.complex128]] = []
    for mode in range(n_jw):
        for local_p in (px, py):
            op = np.array([[1.0 + 0.0j]], dtype=np.complex128)
            for s in range(n_jw):
                op = np.asarray(
                    np.kron(op, local_p if s == mode else (pz if s < mode else i2)),
                    dtype=np.complex128,
                )
            majs.append(op)
    return tuple(majs)


def build_fock_density_matrix_from_covariance(
    omega: NDArray[np.float64],
) -> NDArray[np.complex128]:
    """Build exact 2^{2N}x2^{2N} Gaussian Fock density matrix rho_Omega from skew Omega."""
    arr = np.asarray(omega, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1] or arr.shape[0] % 4 != 0:
        raise ValueError(f"Expected (4N, 4N) covariance matrix, got shape {arr.shape}")
    n_sites = arr.shape[0] // 4
    n_jw = 2 * n_sites
    dim = 1 << n_jw
    skew = 0.5 * (arr - arr.T)
    if float(np.max(np.abs(skew))) <= 1e-15:
        return np.eye(dim, dtype=np.complex128) / float(dim)

    schur_res = canonical_skew_schur(skew)
    if float(np.max(schur_res.energies)) > 1.0 + 1e-10:
        raise ValueError(
            f"Non-physical Gaussian covariance: max singular value {float(np.max(schur_res.energies))} > 1"
        )
    majs = build_fock_majorana_operators(n_sites)
    q_mat = schur_res.Q
    rho = np.eye(dim, dtype=np.complex128) / float(dim)
    eye_d = np.eye(dim, dtype=np.complex128)
    for k in range(n_jw):
        s_k = float(np.clip(schur_res.energies[k], 0.0, 1.0))
        if s_k <= 1e-15:
            continue
        c_a = np.zeros((dim, dim), dtype=np.complex128)
        c_b = np.zeros((dim, dim), dtype=np.complex128)
        for p in range(4 * n_sites):
            qa = float(q_mat[p, 2 * k])
            qb = float(q_mat[p, 2 * k + 1])
            if qa != 0.0:
                c_a += qa * majs[p]
            if qb != 0.0:
                c_b += qb * majs[p]
        rho = rho @ (eye_d + s_k * (1.0j * (c_a @ c_b)))
    return np.asarray(0.5 * (rho + rho.conj().T), dtype=np.complex128)


def build_fock_spin_hamiltonian(
    n_sites: int,
    bonds: list[tuple[int, int, NDArray[np.float64]]],
    h_fields: NDArray[np.float64] | None = None,
    *,
    eta: float = -1.0,
    c_exchange: NDArray[np.float64] | None = None,
    c_zeeman: NDArray[np.float64] | None = None,
    basis: MajoranaBasis = "kitaev_mf",
) -> NDArray[np.complex128]:
    """Assemble exact 2^{2N}x2^{2N} extended spin Hamiltonian under general (eta, C) lifts."""
    majs = build_fock_majorana_operators(n_sites)
    dim = 1 << (2 * n_sites)
    h_mat = np.zeros((dim, dim), dtype=np.complex128)

    def _site_pauli(
        site: int, axis: int, c_mat: NDArray[np.float64] | None
    ) -> NDArray[np.complex128]:
        x_mat = spin_lift_matrix(axis, eta=eta, c_matrix=c_mat, basis=basis)
        op = np.zeros((dim, dim), dtype=np.complex128)
        loc = majs[4 * site : 4 * site + 4]
        for mu in range(4):
            for nu in range(4):
                if x_mat[mu, nu] != 0.0:
                    op += (0.5j * x_mat[mu, nu]) * (loc[mu] @ loc[nu])
        return op

    ex_ops = [{a: _site_pauli(s, a, c_exchange) for a in (1, 2, 3)} for s in range(n_sites)]
    for i, j, j_ten in bonds:
        for a in (1, 2, 3):
            for b in (1, 2, 3):
                j_val = float(j_ten[a - 1, b - 1])
                if j_val != 0.0:
                    h_mat += j_val * (ex_ops[i][a] @ ex_ops[j][b])

    if h_fields is not None:
        h_arr = np.asarray(h_fields, dtype=np.float64)
        if h_arr.shape == (3,):
            h_arr = np.broadcast_to(h_arr, (n_sites, 3))
        if h_arr.shape != (n_sites, 3):
            raise ValueError(f"h_fields must have shape (3,) or ({n_sites}, 3), got {h_arr.shape}")
        z_ops = [{a: _site_pauli(s, a, c_zeeman) for a in (1, 2, 3)} for s in range(n_sites)]
        for s in range(n_sites):
            for a in (1, 2, 3):
                if h_arr[s, a - 1] != 0.0:
                    h_mat -= float(h_arr[s, a - 1]) * z_ops[s][a]
    return np.asarray(0.5 * (h_mat + h_mat.conj().T), dtype=np.complex128)


def evaluate_fock_physical_projection(
    omega: NDArray[np.float64],
    *,
    h_fock: NDArray[np.complex128] | None = None,
    basis: MajoranaBasis = "kitaev_mf",
    weight_tol: float = 1e-14,
    raise_on_zero_weight: bool = False,
) -> FockProjectionOracleResult:
    """Evaluate exact 2^{2N} Fock weight, local parities, gauge Casimirs, and projected energy."""
    n_sites = omega.shape[0] // 4
    dim = 1 << (2 * n_sites)
    majs = build_fock_majorana_operators(n_sites)
    rho = build_fock_density_matrix_from_covariance(omega)
    eye_d = np.eye(dim, dtype=np.complex128)
    gauge_mats = SO4_L if basis == "kitaev_mf" else SO4_R

    p_global = eye_d.copy()
    d_total = eye_d.copy()
    site_d = np.empty(n_sites, dtype=np.float64)
    site_cas = np.empty(n_sites, dtype=np.float64)
    max_g = 0.0

    for s in range(n_sites):
        loc = majs[4 * s : 4 * s + 4]
        d_op = (
            loc[0] @ loc[1] @ loc[2] @ loc[3]
            if basis == "kitaev_mf"
            else loc[1] @ loc[2] @ loc[3] @ loc[0]
        )
        p_local = 0.5 * (eye_d + d_op)
        p_global = p_global @ p_local
        d_total = d_total @ d_op
        site_d[s] = float(np.trace(rho @ d_op).real)

        cas_op = np.zeros((dim, dim), dtype=np.complex128)
        for ax in CARTESIAN_AXES:
            g_m = gauge_mats[ax]
            g_op = np.zeros((dim, dim), dtype=np.complex128)
            for mu in range(4):
                for nu in range(4):
                    if g_m[mu, nu] != 0.0:
                        g_op += (0.25j * g_m[mu, nu]) * (loc[mu] @ loc[nu])
            max_g = max(max_g, abs(float(np.trace(rho @ g_op).real)))
            cas_op += g_op @ g_op
        site_cas[s] = float(np.trace(rho @ cas_op).real)

    weight_fock = float(np.trace(rho @ p_global).real)
    tot_par = float(np.trace(rho @ d_total).real)
    e_unproj = float(np.trace(rho @ h_fock).real) if h_fock is not None else None

    if weight_fock <= weight_tol:
        if raise_on_zero_weight:
            raise ZeroPhysicalWeightError(weight_fock, weight_tol, context=f"N={n_sites} Fock")
        e_proj = None
    elif h_fock is not None:
        e_proj = float(np.trace(p_global @ rho @ p_global @ h_fock).real / weight_fock)
    else:
        e_proj = None

    return FockProjectionOracleResult(
        n_sites=n_sites,
        weight_fock=weight_fock,
        site_d_expect=site_d,
        total_parity_expect=tot_par,
        site_casimir=site_cas,
        max_gauge_first_moment=max_g,
        unprojected_energy=e_unproj,
        projected_energy=e_proj,
    )


def evaluate_gaussian_physical_weight(
    omega: NDArray[np.float64],
    *,
    a_mat: NDArray[np.float64] | None = None,
    basis: MajoranaBasis = "kitaev_mf",
    a_mat_basis: MajoranaBasis | None = None,
    weight_tol: float = 1e-14,
    include_fock: bool = True,
    raise_on_zero_weight: bool = False,
) -> PhysicalWeightReport:
    """Certify physical weight across Pfaffian subset-sum, finite-Fock, and Thouless oracles."""
    n_sites = omega.shape[0] // 4
    leakage = compute_local_gauge_leakage(omega, basis=basis)
    w_pf = compute_gaussian_physical_weight_pfaffian(omega, basis=basis)
    pf_sign = -1.0 if basis == "kitaev_mf" else +1.0
    tot_par = float((pf_sign**n_sites) * complex_pfaffian(omega.astype(np.complex128)).real)

    w_fock: float | None = None
    fock_diff: float | None = None
    if include_fock and n_sites <= 4:
        fock_res = evaluate_fock_physical_projection(omega, basis=basis, weight_tol=weight_tol)
        w_fock = fock_res.weight_fock
        fock_diff = abs(w_fock - w_pf)

    w_th: float | None = None
    th_diff: float | None = None
    status: ProjectionStatus = "physical" if w_pf > weight_tol else "zero_physical_weight"

    eff_a_basis: MajoranaBasis = basis if a_mat_basis is None else a_mat_basis
    is_pure = float(np.max(np.abs(omega @ omega + np.eye(4 * n_sites)))) < 1e-8
    if a_mat is not None:
        parent_a: NDArray[np.float64] | None = (
            conjugate_multisite_p0(a_mat) if eff_a_basis == "conventions_v2" else a_mat
        )
    elif is_pure:
        parent_a = conjugate_multisite_p0(-omega) if basis == "conventions_v2" else -omega
    else:
        parent_a = None
    if parent_a is not None and n_sites <= 14:
        tdata = build_thouless_data(parent_a, n_sites)
        if tdata is None:
            if w_pf > weight_tol:
                status = "singular_thouless_chart"
            else:
                w_th = 0.0
                th_diff = abs(w_pf)
        else:
            ref, z_eff, _ = tdata
            _, w_th = compute_thouless_physical_weight(ref, z_eff, weight_tol=weight_tol)
            th_diff = abs(w_th - w_pf)

    if w_pf <= weight_tol and raise_on_zero_weight:
        raise ZeroPhysicalWeightError(w_pf, weight_tol, context=f"N={n_sites} Pfaffian oracle")

    return PhysicalWeightReport(
        n_sites=n_sites,
        weight_pfaffian=w_pf,
        weight_fock=w_fock,
        weight_thouless=w_th,
        total_parity_expect=tot_par,
        is_physical=w_pf > weight_tol,
        status=status,
        local_leakage=leakage,
        fock_vs_pfaffian_diff=fock_diff,
        thouless_vs_pfaffian_diff=th_diff,
    )


def build_heisenberg_dimer_counterexample(
    j_coupling: float = 1.0,
    n_copies: int = 1,
) -> HeisenbergDimerCounterexample:
    """Build exact Heisenberg dimer zero-weight counterexample (n_copies=1: N=2, 2: N=4 even)."""
    if n_copies not in (1, 2):
        raise ValueError(f"n_copies must be 1 (N=2) or 2 (N=4), got {n_copies}")
    if j_coupling <= 0.0:
        raise ValueError(f"j_coupling must be > 0 (ferromagnetic), got {j_coupling}")

    n_sites = 2 * n_copies
    q_blk = np.diag(np.array([-1.0, 1.0, 1.0, 1.0], dtype=np.float64))
    omega_dimer = np.zeros((8, 8), dtype=np.float64)
    omega_dimer[:4, 4:] = q_blk
    omega_dimer[4:, :4] = -q_blk.T

    omega = np.zeros((4 * n_sites, 4 * n_sites), dtype=np.float64)
    bonds: list[tuple[int, int, NDArray[np.float64]]] = []
    j_mat = -float(j_coupling) * np.eye(3, dtype=np.float64)
    for copy_idx in range(n_copies):
        s0 = 2 * copy_idx
        omega[4 * s0 : 4 * (s0 + 2), 4 * s0 : 4 * (s0 + 2)] = omega_dimer
        bonds.append((s0, s0 + 1, j_mat))

    h_m1 = build_fock_spin_hamiltonian(n_sites, bonds, eta=-1.0)
    h_0 = build_fock_spin_hamiltonian(n_sites, bonds, eta=0.0)
    h_p1 = build_fock_spin_hamiltonian(n_sites, bonds, eta=+1.0)

    fock_m1 = evaluate_fock_physical_projection(omega, h_fock=h_m1)
    fock_0 = evaluate_fock_physical_projection(omega, h_fock=h_0)
    fock_p1 = evaluate_fock_physical_projection(omega, h_fock=h_p1)
    w_pf = compute_gaussian_physical_weight_pfaffian(omega)
    dimer_par = float(complex_pfaffian(omega_dimer.astype(np.complex128)).real)

    guard_triggered = False
    try:
        evaluate_fock_physical_projection(
            omega, h_fock=h_m1, weight_tol=1e-14, raise_on_zero_weight=True
        )
    except ZeroPhysicalWeightError:
        guard_triggered = True

    assert fock_m1.unprojected_energy is not None
    assert fock_0.unprojected_energy is not None
    assert fock_p1.unprojected_energy is not None

    return HeisenbergDimerCounterexample(
        n_copies=n_copies,
        n_sites=n_sites,
        j_coupling=float(j_coupling),
        e_phys_min=-float(n_copies) * float(j_coupling),
        e_unproj_eta_minus1=fock_m1.unprojected_energy,
        e_unproj_eta_zero=fock_0.unprojected_energy,
        e_unproj_eta_plus1=fock_p1.unprojected_energy,
        max_gauge_first_moment=fock_m1.max_gauge_first_moment,
        total_casimir=float(np.sum(fock_m1.site_casimir)),
        dimer_parity_product=dimer_par,
        total_parity_expect=fock_m1.total_parity_expect,
        weight_fock=fock_m1.weight_fock,
        weight_pfaffian=w_pf,
        zero_weight_guard_triggered=guard_triggered,
    )


__all__ = [
    "ClusterBranchComparison",
    "FockProjectionOracleResult",
    "GeneralLiftSolveResult",
    "HeisenbergDimerCounterexample",
    "LocalGaugeLeakageCertificate",
    "MatchedPAVVAPResult",
    "MultiplierMode",
    "PhysicalWeightReport",
    "ProjectionStatus",
    "ZeemanAbsorptionResult",
    "ZeroPhysicalWeightError",
    "build_fock_density_matrix_from_covariance",
    "build_fock_majorana_operators",
    "build_fock_spin_hamiltonian",
    "build_heisenberg_dimer_counterexample",
    "compare_matched_pav_vs_vap",
    "compute_gaussian_physical_weight_pfaffian",
    "compute_general_lift_gaussian_energy",
    "compute_local_gauge_leakage",
    "compute_thouless_physical_weight",
    "evaluate_exact_projected_energy_general",
    "evaluate_fock_physical_projection",
    "evaluate_gaussian_physical_weight",
    "extract_onsite_blocks",
    "solve_general_lift_scmft",
    "spin_lift_matrix",
    "verify_zeeman_absorption_a05",
]
