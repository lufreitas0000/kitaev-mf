"""#29 A05 Zeeman-absorption oracle and matched-parent PAV vs VAP small-cluster helper.

Separated from ``projection_oracles.py`` to keep every module compact and cohesive (`<= 700` LOC).
"""

from __future__ import annotations

from dataclasses import dataclass
from math import sqrt
from typing import Literal

import numpy as np
import torch
from numpy.typing import NDArray
from scipy.optimize import minimize

from kitaev_mf.domain.constants import G_MATRICES, M_MATRICES, N_MATRICES
from kitaev_mf.domain.lattice import UnitCell
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.canonical_skew import canonical_skew_schur
from kitaev_mf.services.correlators import (
    compute_correlators_from_bloch,
    compute_gauge_residuals,
)
from kitaev_mf.services.gutzwiller_diagnostics import (
    compute_gaussian_physical_weight_pfaffian,
    compute_local_gauge_leakage,
    compute_thouless_physical_weight,
    extract_onsite_blocks,
    spin_lift_matrix,
)
from kitaev_mf.services.gutzwiller_projection import (
    build_thouless_data,
    torus_bonds,
    torus_site,
)

MultiplierMode = Literal["unrestricted", "zero", "scalar"]


@dataclass(frozen=True, slots=True)
class GeneralLiftSolveResult:
    """Converged Bloch scMFT state and diagnostics under general (eta_exchange, C_Z) lifts."""

    state: MeanFieldState
    energy_per_cell: float
    energy_per_site: float
    max_gauge_residual: float
    correlator_residual: float
    converged: bool
    iterations: int


@dataclass(frozen=True, slots=True)
class ZeemanAbsorptionResult:
    """Exact #29 A05 verification across unrestricted, zero, scalar, and quartic-eta controls."""

    unrestricted_energy_diff: float
    unrestricted_u_diff: float
    unrestricted_v_diff: float
    unrestricted_lambda_shift_err: float
    zero_lambda_energy_diff: float
    zero_lambda_state_diff: float
    zero_lambda_max_gauge_res: float
    scalar_ansatz_energy_diff: float
    scalar_ansatz_state_diff: float
    quartic_eta_energy_diff: float
    quartic_eta_state_diff: float
    unrestricted_invariant: bool
    restricted_and_quartic_break: bool


@dataclass(frozen=True, slots=True)
class ClusterBranchComparison:
    """Matched finite-cluster unprojected vs exact Gutzwiller-projected branch observables."""

    branch_name: str
    converged: bool
    max_gauge_residual: float
    mean_local_leakage: float
    e_unproj_per_site: float
    physical_weight: float
    e_proj_per_site: float | None
    is_physical: bool


@dataclass(frozen=True, slots=True)
class MatchedPAVVAPResult:
    """Matched-parent finite-cluster PAV vs VAP comparison on an N=2, 4, or 8 periodic torus."""

    nx: int
    ny: int
    n_sites: int
    bc_twist: tuple[int, int]
    branches: tuple[ClusterBranchComparison, ...]
    unprojected_winner: str | None
    projected_winner: str | None
    unprojected_ordering_matches_projected: bool
    e_pav_best_per_site: float | None
    e_vap_per_site: float | None
    vap_weight: float | None
    vap_energy_improvement: float | None


def _assemble_general_lift_bloch(
    k_pts: NDArray[np.float64],
    cell: UnitCell,
    params: ModelParameters,
    state: MeanFieldState,
    *,
    eta_exchange: float = -1.0,
    c_zeeman: NDArray[np.float64] | None = None,
) -> torch.Tensor:
    """Assemble Bloch H(k) for general exchange lift ``eta_exchange`` and Zeeman matrix ``C_Z``."""
    num_sub = cell.num_sublattices
    num_bonds = len(cell.bonds)
    x_mats = {a: spin_lift_matrix(a, eta=eta_exchange, basis="kitaev_mf") for a in (1, 2, 3)}
    z_mats = {
        a: spin_lift_matrix(a, eta=-1.0, c_matrix=c_zeeman, basis="kitaev_mf") for a in (1, 2, 3)
    }

    tr_v_x = np.zeros((num_sub, 3), dtype=np.float64)
    for s in range(num_sub):
        for b_a in (1, 2, 3):
            tr_v_x[s, b_a - 1] = float(np.trace(state.V[s].T @ x_mats[b_a]))

    b_mats = np.zeros((num_sub, 4, 4), dtype=np.float64)
    for bond in cell.bonds:
        s_i, s_j = bond.sublattice_i, bond.sublattice_j
        j_mat = params.exchange_matrix(bond.bond_type)
        for a in (1, 2, 3):
            for b_a in (1, 2, 3):
                c_i = float(j_mat[a - 1, b_a - 1]) * tr_v_x[s_j, b_a - 1]
                if c_i != 0.0:
                    b_mats[s_i] += c_i * x_mats[a]
                c_j = float(j_mat[b_a - 1, a - 1]) * tr_v_x[s_i, b_a - 1]
                if c_j != 0.0:
                    b_mats[s_j] += c_j * x_mats[a]

    h_vec = params.h_vec
    for s in range(num_sub):
        for g_a in (1, 2, 3):
            lam_v = float(state.lambdas[s, g_a - 1])
            if lam_v != 0.0:
                b_mats[s] += lam_v * G_MATRICES[g_a]
            h_v = float(h_vec[g_a - 1])
            if h_v != 0.0:
                b_mats[s] -= 2.0 * h_v * z_mats[g_a]

    a_mats = np.zeros((num_bonds, 4, 4), dtype=np.float64)
    for b_idx, bond in enumerate(cell.bonds):
        j_mat = params.exchange_matrix(bond.bond_type)
        u_b = state.U[b_idx]
        for a in (1, 2, 3):
            for b_a in (1, 2, 3):
                j_v = float(j_mat[a - 1, b_a - 1])
                if j_v != 0.0:
                    a_mats[b_idx] += 2.0 * j_v * (x_mats[a] @ u_b @ x_mats[b_a])

    dim = 4 * num_sub
    h_np = np.zeros((k_pts.shape[0], dim, dim), dtype=np.complex128)
    for s in range(num_sub):
        h_np[:, 4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = 0.25j * b_mats[s]
    k1, k2 = k_pts[:, 0], k_pts[:, 1]
    for b_idx, bond in enumerate(cell.bonds):
        s_i, s_j = bond.sublattice_i, bond.sublattice_j
        n1, n2 = bond.cell_offset
        phase = np.exp(1.0j * 2.0 * np.pi * (k1 * n1 + k2 * n2))[:, None, None]
        h_np[:, 4 * s_i : 4 * s_i + 4, 4 * s_j : 4 * s_j + 4] += 0.25j * a_mats[b_idx] * phase
        h_np[:, 4 * s_j : 4 * s_j + 4, 4 * s_i : 4 * s_i + 4] -= (
            0.25j * a_mats[b_idx].T * np.conj(phase)
        )
    return torch.from_numpy(h_np)


def compute_general_lift_gaussian_energy(
    state: MeanFieldState,
    cell: UnitCell,
    params: ModelParameters,
    *,
    eta_exchange: float = -1.0,
    c_zeeman: NDArray[np.float64] | None = None,
) -> float:
    """Compute variational Gaussian energy per unit cell under general (eta_exchange, C_Z)."""
    num_sub = cell.num_sublattices
    x_mats = {a: spin_lift_matrix(a, eta=eta_exchange, basis="kitaev_mf") for a in (1, 2, 3)}
    z_mats = {
        a: spin_lift_matrix(a, eta=-1.0, c_matrix=c_zeeman, basis="kitaev_mf") for a in (1, 2, 3)
    }
    moments_x = np.zeros((num_sub, 3), dtype=np.float64)
    moments_z = np.zeros((num_sub, 3), dtype=np.float64)
    gauge_res = np.zeros((num_sub, 3), dtype=np.float64)
    for s in range(num_sub):
        v_s = state.V[s]
        for a in (1, 2, 3):
            moments_x[s, a - 1] = float(np.trace(v_s.T @ x_mats[a]))
            moments_z[s, a - 1] = float(np.trace(v_s.T @ z_mats[a]))
            gauge_res[s, a - 1] = float(np.trace(G_MATRICES[a] @ v_s))

    e_ex = 0.0
    for b_idx, bond in enumerate(cell.bonds):
        s_i, s_j = bond.sublattice_i, bond.sublattice_j
        j_mat = params.exchange_matrix(bond.bond_type)
        u_b = state.U[b_idx]
        for a in (1, 2, 3):
            for b_a in (1, 2, 3):
                j_v = float(j_mat[a - 1, b_a - 1])
                if j_v == 0.0:
                    continue
                contr = float(np.trace(x_mats[a].T @ u_b @ x_mats[b_a] @ u_b.T))
                e_ex += j_v * (0.25 * moments_x[s_i, a - 1] * moments_x[s_j, b_a - 1] - 0.5 * contr)

    e_field = -0.5 * float(np.sum(moments_z * params.h_vec[None, :]))
    e_mult = -0.25 * float(np.sum(state.lambdas * gauge_res))
    return float(e_ex + e_field + e_mult)


def solve_general_lift_scmft(
    cell: UnitCell,
    params: ModelParameters,
    initial_state: MeanFieldState,
    config: SolverConfig,
    *,
    eta_exchange: float = -1.0,
    c_zeeman: NDArray[np.float64] | None = None,
    multiplier_mode: MultiplierMode = "unrestricted",
    scalar_direction: tuple[float, float, float] = (1.0, 1.0, 1.0),
) -> GeneralLiftSolveResult:
    """Solve translationally invariant scMFT under general (eta_exchange, C_Z, multiplier_mode)."""
    k_grid = cell.make_k_grid(*config.k_grid_shape)
    e_dir = np.asarray(scalar_direction, dtype=np.float64)
    e_dir = e_dir / float(np.linalg.norm(e_dir))

    def _project_lambda(lam: NDArray[np.float64]) -> NDArray[np.float64]:
        if multiplier_mode == "zero":
            return np.zeros_like(lam)
        if multiplier_mode == "scalar":
            return np.asarray((lam @ e_dir)[:, None] * e_dir[None, :], dtype=np.float64)
        return np.asarray(lam, dtype=np.float64)

    curr = MeanFieldState(
        U=initial_state.U.copy(),
        V=initial_state.V.copy(),
        lambdas=_project_lambda(initial_state.lambdas.copy()),
    )
    alpha = float(config.mixing_alpha)
    lam_step = float(config.lambda_step)
    converged = False
    corr_res = 1.0
    max_g = 1.0
    iters = 0

    for it in range(1, config.max_iterations + 1):
        iters = it
        h_k = _assemble_general_lift_bloch(
            k_grid, cell, params, curr, eta_exchange=eta_exchange, c_zeeman=c_zeeman
        )
        u_new, v_new = compute_correlators_from_bloch(h_k, cell, k_grid, symmetrize_onsite=True)
        g_res = compute_gauge_residuals(v_new)
        g_eff = _project_lambda(g_res)
        corr_res = max(float(np.max(np.abs(u_new - curr.U))), float(np.max(np.abs(v_new - curr.V))))
        max_g = float(np.max(np.abs(g_res)))
        if corr_res < config.tol_correlator and float(np.max(np.abs(g_eff))) < config.tol_gauge:
            converged = True
            curr = MeanFieldState(U=u_new, V=v_new, lambdas=curr.lambdas.copy())
            break
        u_next = (1.0 - alpha) * curr.U + alpha * u_new
        v_raw = (1.0 - alpha) * curr.V + alpha * v_new
        v_next = 0.5 * (v_raw - np.swapaxes(v_raw, -1, -2))
        lam_next = _project_lambda(curr.lambdas - lam_step * g_eff)
        curr = MeanFieldState(U=u_next, V=v_next, lambdas=lam_next)

    e_cell = compute_general_lift_gaussian_energy(
        curr, cell, params, eta_exchange=eta_exchange, c_zeeman=c_zeeman
    )
    return GeneralLiftSolveResult(
        state=curr,
        energy_per_cell=e_cell,
        energy_per_site=e_cell / float(cell.num_sublattices),
        max_gauge_residual=max_g,
        correlator_residual=corr_res,
        converged=converged,
        iterations=iters,
    )


def verify_zeeman_absorption_a05(
    cell: UnitCell,
    params: ModelParameters,
    config: SolverConfig,
    *,
    c_zeeman_alt: NDArray[np.float64] | None = None,
    eta_alt: float = 0.0,
    initial_state: MeanFieldState | None = None,
) -> ZeemanAbsorptionResult:
    """Verify #29 A05 Zeeman-absorption invariance and its exact failure boundaries."""
    seed = (
        initial_state
        if initial_state is not None
        else MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=-0.52)
    )
    c_base = -np.eye(3, dtype=np.float64)
    c_alt = np.zeros((3, 3), dtype=np.float64) if c_zeeman_alt is None else np.asarray(c_zeeman_alt)
    delta_c = c_alt - c_base

    res_unr_base = solve_general_lift_scmft(
        cell,
        params,
        seed,
        config,
        eta_exchange=-1.0,
        c_zeeman=c_base,
        multiplier_mode="unrestricted",
    )
    expected_lam_alt = res_unr_base.state.lambdas - (params.h_vec @ delta_c)[None, :]
    seed_shifted = MeanFieldState(
        U=seed.U.copy(),
        V=seed.V.copy(),
        lambdas=seed.lambdas - (params.h_vec @ delta_c)[None, :],
    )
    res_unr_alt = solve_general_lift_scmft(
        cell,
        params,
        seed_shifted,
        config,
        eta_exchange=-1.0,
        c_zeeman=c_alt,
        multiplier_mode="unrestricted",
    )
    unr_e_diff = abs(res_unr_alt.energy_per_site - res_unr_base.energy_per_site)
    unr_u_diff = float(np.max(np.abs(res_unr_alt.state.U - res_unr_base.state.U)))
    unr_v_diff = float(np.max(np.abs(res_unr_alt.state.V - res_unr_base.state.V)))
    unr_lam_err = float(np.max(np.abs(res_unr_alt.state.lambdas - expected_lam_alt)))

    res_z0_base = solve_general_lift_scmft(
        cell, params, seed, config, eta_exchange=-1.0, c_zeeman=c_base, multiplier_mode="zero"
    )
    res_z0_alt = solve_general_lift_scmft(
        cell, params, seed, config, eta_exchange=-1.0, c_zeeman=c_alt, multiplier_mode="zero"
    )
    z0_e_diff = abs(res_z0_alt.energy_per_site - res_z0_base.energy_per_site)
    z0_s_diff = max(
        float(np.max(np.abs(res_z0_alt.state.U - res_z0_base.state.U))),
        float(np.max(np.abs(res_z0_alt.state.V - res_z0_base.state.V))),
    )

    res_sc_base = solve_general_lift_scmft(
        cell, params, seed, config, eta_exchange=-1.0, c_zeeman=c_base, multiplier_mode="scalar"
    )
    res_sc_alt = solve_general_lift_scmft(
        cell, params, seed, config, eta_exchange=-1.0, c_zeeman=c_alt, multiplier_mode="scalar"
    )
    sc_e_diff = abs(res_sc_alt.energy_per_site - res_sc_base.energy_per_site)
    sc_s_diff = max(
        float(np.max(np.abs(res_sc_alt.state.U - res_sc_base.state.U))),
        float(np.max(np.abs(res_sc_alt.state.V - res_sc_base.state.V))),
    )

    res_eta = solve_general_lift_scmft(
        cell,
        params,
        seed,
        config,
        eta_exchange=eta_alt,
        c_zeeman=c_base,
        multiplier_mode="unrestricted",
    )
    eta_e_diff = abs(res_eta.energy_per_site - res_unr_base.energy_per_site)
    eta_s_diff = max(
        float(np.max(np.abs(res_eta.state.U - res_unr_base.state.U))),
        float(np.max(np.abs(res_eta.state.V - res_unr_base.state.V))),
    )

    unr_ok = (
        res_unr_base.converged
        and res_unr_alt.converged
        and unr_e_diff < 1e-10
        and unr_u_diff < 1e-8
        and unr_v_diff < 1e-8
        and unr_lam_err < 1e-8
    )
    breaks_ok = (z0_s_diff > 1e-4) and (eta_e_diff > 1e-4)

    return ZeemanAbsorptionResult(
        unrestricted_energy_diff=unr_e_diff,
        unrestricted_u_diff=unr_u_diff,
        unrestricted_v_diff=unr_v_diff,
        unrestricted_lambda_shift_err=unr_lam_err,
        zero_lambda_energy_diff=z0_e_diff,
        zero_lambda_state_diff=z0_s_diff,
        zero_lambda_max_gauge_res=max(
            res_z0_base.max_gauge_residual, res_z0_alt.max_gauge_residual
        ),
        scalar_ansatz_energy_diff=sc_e_diff,
        scalar_ansatz_state_diff=sc_s_diff,
        quartic_eta_energy_diff=eta_e_diff,
        quartic_eta_state_diff=eta_s_diff,
        unrestricted_invariant=unr_ok,
        restricted_and_quartic_break=breaks_ok,
    )


def evaluate_exact_projected_energy_general(
    nx: int,
    ny: int,
    params: ModelParameters,
    psi: NDArray[np.complex128],
) -> float:
    """Evaluate exact physical spin energy per site on 2^N vector ``psi`` for general ModelParameters."""
    n_sites = 2 * nx * ny
    dim = 1 << n_sites
    idx = np.arange(dim, dtype=np.int32)
    sx = [np.where((idx >> s) & 1, 1.0, -1.0) for s in range(n_sites)]
    py_ph = [np.where((idx >> s) & 1, 1.0j, -1.0j) for s in range(n_sites)]

    def _apply_pauli(vec: NDArray[np.complex128], site: int, comp: int) -> NDArray[np.complex128]:
        if comp == 0:
            return np.asarray(sx[site] * vec, dtype=np.complex128)
        flipped = vec[idx ^ (1 << site)]
        if comp == 2:
            return np.asarray(flipped, dtype=np.complex128)
        return np.asarray(py_ph[site] * flipped, dtype=np.complex128)

    e_tot = 0.0
    axis_to_bt = {"x": 1, "y": 2, "z": 3}
    for u, v, ax in torus_bonds(nx, ny):
        j_mat = params.exchange_matrix(axis_to_bt[ax])
        for a in range(3):
            for b in range(3):
                j_v = float(j_mat[a, b])
                if j_v != 0.0:
                    w_vec = _apply_pauli(_apply_pauli(psi, v, b), u, a)
                    e_tot += j_v * float(np.vdot(psi, w_vec).real)

    h_vec = params.h_vec
    for s in range(n_sites):
        for a in range(3):
            if h_vec[a] != 0.0:
                e_tot -= float(h_vec[a]) * float(np.vdot(psi, _apply_pauli(psi, s, a)).real)
    return float(e_tot / float(n_sites))


def _assemble_torus_matrix_from_omega(
    nx: int,
    ny: int,
    params: ModelParameters,
    omega: NDArray[np.float64],
    lambdas: NDArray[np.float64],
    bc_twist: tuple[int, int],
) -> tuple[NDArray[np.float64], float]:
    """Assemble matched finite-torus Majorana matrix A and unprojected eta=-1 energy per site."""
    n_sites = 2 * nx * ny
    axis_to_bt = {"x": 1, "y": 2, "z": 3}
    mat = np.zeros((4 * n_sites, 4 * n_sites), dtype=np.float64)
    v_blocks = extract_onsite_blocks(omega)
    tr_v_n = np.zeros((n_sites, 3), dtype=np.float64)
    for s in range(n_sites):
        for a in (1, 2, 3):
            tr_v_n[s, a - 1] = float(np.trace(v_blocks[s].T @ N_MATRICES[a]))

    e_ex = 0.0
    for x in range(nx):
        for y in range(ny):
            sa = torus_site(nx, ny, x, y, 0)
            bond_specs = (
                (sa, torus_site(nx, ny, x, y, 1), "z", 1.0),
                (
                    sa,
                    torus_site(nx, ny, x + 1, y, 1),
                    "x",
                    float(bc_twist[0]) if x == nx - 1 else 1.0,
                ),
                (
                    sa,
                    torus_site(nx, ny, x, y + 1, 1),
                    "y",
                    float(bc_twist[1]) if y == ny - 1 else 1.0,
                ),
            )
            for s_i, s_j, ax, sgn in bond_specs:
                j_mat = params.exchange_matrix(axis_to_bt[ax])
                u_b = sgn * omega[4 * s_i : 4 * s_i + 4, 4 * s_j : 4 * s_j + 4]
                a_blk = np.zeros((4, 4), dtype=np.float64)
                for a in (1, 2, 3):
                    for b in (1, 2, 3):
                        j_v = float(j_mat[a - 1, b - 1])
                        if j_v == 0.0:
                            continue
                        a_blk += 2.0 * j_v * (N_MATRICES[a] @ u_b @ N_MATRICES[b])
                        mat[4 * s_i : 4 * s_i + 4, 4 * s_i : 4 * s_i + 4] += (
                            j_v * tr_v_n[s_j, b - 1] * N_MATRICES[a]
                        )
                        mat[4 * s_j : 4 * s_j + 4, 4 * s_j : 4 * s_j + 4] += (
                            j_v * tr_v_n[s_i, a - 1] * N_MATRICES[b]
                        )
                        contr = float(np.trace(N_MATRICES[a].T @ u_b @ N_MATRICES[b] @ u_b.T))
                        e_ex += j_v * (0.25 * tr_v_n[s_i, a - 1] * tr_v_n[s_j, b - 1] - 0.5 * contr)
                mat[4 * s_i : 4 * s_i + 4, 4 * s_j : 4 * s_j + 4] += sgn * a_blk
                mat[4 * s_j : 4 * s_j + 4, 4 * s_i : 4 * s_i + 4] -= sgn * a_blk.T

    h_vec = params.h_vec
    e_field = 0.0
    e_mult = 0.0
    for s in range(n_sites):
        for g in (1, 2, 3):
            if lambdas[s, g - 1] != 0.0:
                mat[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] += (
                    float(lambdas[s, g - 1]) * G_MATRICES[g]
                )
                e_mult -= (
                    0.25 * float(lambdas[s, g - 1]) * float(np.trace(G_MATRICES[g] @ v_blocks[s]))
                )
            if h_vec[g - 1] != 0.0:
                mat[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] -= (
                    2.0 * float(h_vec[g - 1]) * N_MATRICES[g]
                )
                e_field -= 0.5 * float(h_vec[g - 1]) * tr_v_n[s, g - 1]

    a_skew = np.asarray(0.5 * (mat - mat.T), dtype=np.float64)
    return a_skew, float((e_ex + e_field + e_mult) / float(n_sites))


def _covariance_from_skew_matrix(a_mat: NDArray[np.float64]) -> NDArray[np.float64]:
    """Compute zero-temperature Gaussian covariance Omega = i sgn(i A) from real skew A."""
    schur_res = canonical_skew_schur(a_mat)
    m = a_mat.shape[0]
    sigma = np.zeros((m, m), dtype=np.float64)
    for k, eps in enumerate(schur_res.energies):
        if eps > 1e-12:
            sigma[2 * k, 2 * k + 1] = -1.0
            sigma[2 * k + 1, 2 * k] = +1.0
    om = schur_res.Q @ sigma @ schur_res.Q.T
    return np.asarray(0.5 * (om - om.T), dtype=np.float64)


def compare_matched_pav_vs_vap(
    nx: int,
    ny: int,
    params: ModelParameters,
    *,
    bc_twist: tuple[int, int] = (-1, -1),
    seed_branches: tuple[str, ...] = ("qsl", "polarized"),
    max_iterations: int = 120,
    tol: float = 1e-7,
    weight_tol: float = 1e-14,
    run_vap: bool = True,
    vap_maxiter: int = 40,
) -> MatchedPAVVAPResult:
    """Compare matched finite-cluster unprojected eta=-1, PAV, and VAP on N=2, 4, or 8 tori."""
    n_sites = 2 * nx * ny
    if n_sites not in (2, 4, 8):
        raise ValueError(f"Matched PAV/VAP helper targets N in {{2, 4, 8}}, got N={n_sites}")

    h_norm = float(np.linalg.norm(params.h_vec))
    pol_dir = (
        params.h_vec / h_norm
        if h_norm > 1e-12
        else np.array([1.0 / sqrt(3.0), 1.0 / sqrt(3.0), 1.0 / sqrt(3.0)], dtype=np.float64)
    )

    def _init_branch(branch: str) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        om = np.zeros((4 * n_sites, 4 * n_sites), dtype=np.float64)
        lams = np.zeros((n_sites, 3), dtype=np.float64)
        if branch == "polarized":
            v_pol = (
                pol_dir[0] * M_MATRICES[1] + pol_dir[1] * M_MATRICES[2] + pol_dir[2] * M_MATRICES[3]
            )
            j_sum = sum((params.exchange_matrix(bt) for bt in (1, 2, 3)), np.zeros((3, 3)))
            lam_pol = params.h_vec - j_sum @ pol_dir
            for s in range(n_sites):
                om[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = v_pol
                lams[s] = lam_pol
        elif branch == "qsl":
            for x in range(nx):
                for y in range(ny):
                    sa = torus_site(nx, ny, x, y, 0)
                    for sb, g_idx, sgn in (
                        (torus_site(nx, ny, x, y, 1), 3, 1.0),
                        (
                            torus_site(nx, ny, x + 1, y, 1),
                            1,
                            float(bc_twist[0]) if x == nx - 1 else 1.0,
                        ),
                        (
                            torus_site(nx, ny, x, y + 1, 1),
                            2,
                            float(bc_twist[1]) if y == ny - 1 else 1.0,
                        ),
                    ):
                        blk = np.zeros((4, 4), dtype=np.float64)
                        blk[0, 0] = -0.52 * sgn
                        blk[g_idx, g_idx] = 1.0 * sgn
                        om[4 * sa : 4 * sa + 4, 4 * sb : 4 * sb + 4] += blk
                        om[4 * sb : 4 * sb + 4, 4 * sa : 4 * sa + 4] -= blk.T
        else:
            raise ValueError(f"Unsupported seed branch {branch!r}")
        return np.asarray(0.5 * (om - om.T), dtype=np.float64), lams

    branch_results: list[ClusterBranchComparison] = []
    best_a_mat: NDArray[np.float64] | None = None
    best_pav: float | None = None

    for branch in seed_branches:
        om, lams = _init_branch(branch)
        converged = False
        max_g = 1.0
        a_mat = np.zeros_like(om)
        e_unproj = 0.0
        for _ in range(max_iterations):
            a_mat, e_unproj = _assemble_torus_matrix_from_omega(nx, ny, params, om, lams, bc_twist)
            om_new = _covariance_from_skew_matrix(a_mat)
            g_res = compute_gauge_residuals(extract_onsite_blocks(om_new))
            max_g = float(np.max(np.abs(g_res)))
            if float(np.max(np.abs(om_new - om))) < tol and max_g < tol:
                om = om_new
                a_mat, e_unproj = _assemble_torus_matrix_from_omega(
                    nx, ny, params, om, lams, bc_twist
                )
                converged = True
                break
            om = 0.5 * (om + om_new)
            om = 0.5 * (om - om.T)
            lams = lams - 0.15 * g_res

        if not converged:
            a_mat, _ = _assemble_torus_matrix_from_omega(nx, ny, params, om, lams, bc_twist)
            om = _covariance_from_skew_matrix(a_mat)
            _, e_unproj = _assemble_torus_matrix_from_omega(nx, ny, params, om, lams, bc_twist)
            max_g = float(np.max(np.abs(compute_gauge_residuals(extract_onsite_blocks(om)))))

        leakage = compute_local_gauge_leakage(om)
        w_pf = compute_gaussian_physical_weight_pfaffian(om)
        e_proj: float | None = None
        if w_pf > weight_tol:
            tdata = build_thouless_data(a_mat, n_sites, allow_zero_mode=True)
            if tdata is not None:
                psi, w_th = compute_thouless_physical_weight(
                    tdata[0], tdata[1], weight_tol=weight_tol
                )
                if w_th > weight_tol:
                    e_proj = evaluate_exact_projected_energy_general(nx, ny, params, psi)
                    if converged and (best_pav is None or e_proj < best_pav):
                        best_pav = e_proj
                        best_a_mat = a_mat.copy()

        branch_results.append(
            ClusterBranchComparison(
                branch_name=branch,
                converged=converged,
                max_gauge_residual=max_g,
                mean_local_leakage=leakage.mean_leakage,
                e_unproj_per_site=e_unproj,
                physical_weight=w_pf,
                e_proj_per_site=e_proj,
                is_physical=w_pf > weight_tol and e_proj is not None,
            )
        )

    conv_branches = [r for r in branch_results if r.converged]
    unproj_winner = (
        min(conv_branches, key=lambda r: r.e_unproj_per_site).branch_name if conv_branches else None
    )
    phys_branches = [r for r in conv_branches if r.is_physical and r.e_proj_per_site is not None]
    proj_winner = (
        min(phys_branches, key=lambda r: float(r.e_proj_per_site or 0.0)).branch_name
        if phys_branches
        else None
    )

    e_vap: float | None = None
    vap_w: float | None = None
    vap_imp: float | None = None
    if run_vap and best_a_mat is not None and best_pav is not None:
        b_spin = np.zeros_like(best_a_mat)
        m_pol = pol_dir[0] * M_MATRICES[1] + pol_dir[1] * M_MATRICES[2] + pol_dir[2] * M_MATRICES[3]
        for s in range(n_sites):
            b_spin[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = -m_pol

        b_hop = np.zeros_like(best_a_mat)
        for x in range(nx):
            for y in range(ny):
                sa = torus_site(nx, ny, x, y, 0)
                for sb, g_idx, sgn in (
                    (torus_site(nx, ny, x, y, 1), 3, 1.0),
                    (
                        torus_site(nx, ny, x + 1, y, 1),
                        1,
                        float(bc_twist[0]) if x == nx - 1 else 1.0,
                    ),
                    (
                        torus_site(nx, ny, x, y + 1, 1),
                        2,
                        float(bc_twist[1]) if y == ny - 1 else 1.0,
                    ),
                ):
                    blk = np.zeros((4, 4), dtype=np.float64)
                    blk[0, 0] = 1.0 * sgn
                    blk[g_idx, g_idx] = -0.5 * sgn
                    b_hop[4 * sa : 4 * sa + 4, 4 * sb : 4 * sb + 4] += blk
                    b_hop[4 * sb : 4 * sb + 4, 4 * sa : 4 * sa + 4] -= blk.T

        def _vap_obj(theta: NDArray[np.float64]) -> float:
            a_try = best_a_mat + float(theta[0]) * b_spin + float(theta[1]) * b_hop
            td = build_thouless_data(0.5 * (a_try - a_try.T), n_sites, allow_zero_mode=True)
            if td is None:
                return 1e6
            psi_try, w_try = compute_thouless_physical_weight(td[0], td[1], weight_tol=weight_tol)
            if w_try <= weight_tol:
                return 1e6
            return evaluate_exact_projected_energy_general(nx, ny, params, psi_try)

        opt = minimize(
            _vap_obj,
            x0=np.zeros(2, dtype=np.float64),
            method="Nelder-Mead",
            options={"maxiter": vap_maxiter, "xatol": 1e-4, "fatol": 1e-6},
        )
        e_cand = float(opt.fun)
        if e_cand <= best_pav:
            e_vap = e_cand
            a_opt = best_a_mat + float(opt.x[0]) * b_spin + float(opt.x[1]) * b_hop
            td_opt = build_thouless_data(0.5 * (a_opt - a_opt.T), n_sites, allow_zero_mode=True)
            if td_opt is not None:
                _, vap_w = compute_thouless_physical_weight(
                    td_opt[0], td_opt[1], weight_tol=weight_tol
                )
        else:
            e_vap = best_pav
            td_base = build_thouless_data(best_a_mat, n_sites, allow_zero_mode=True)
            if td_base is not None:
                _, vap_w = compute_thouless_physical_weight(
                    td_base[0], td_base[1], weight_tol=weight_tol
                )
        vap_imp = best_pav - e_vap

    return MatchedPAVVAPResult(
        nx=nx,
        ny=ny,
        n_sites=n_sites,
        bc_twist=bc_twist,
        branches=tuple(branch_results),
        unprojected_winner=unproj_winner,
        projected_winner=proj_winner,
        unprojected_ordering_matches_projected=bool(
            unproj_winner is not None and proj_winner is not None and proj_winner == unproj_winner
        ),
        e_pav_best_per_site=best_pav,
        e_vap_per_site=e_vap,
        vap_weight=vap_w,
        vap_energy_improvement=vap_imp,
    )


__all__ = [
    "ClusterBranchComparison",
    "GeneralLiftSolveResult",
    "MatchedPAVVAPResult",
    "MultiplierMode",
    "ZeemanAbsorptionResult",
    "compare_matched_pav_vs_vap",
    "compute_general_lift_gaussian_energy",
    "evaluate_exact_projected_energy_general",
    "solve_general_lift_scmft",
    "verify_zeeman_absorption_a05",
]
