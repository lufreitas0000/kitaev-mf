"""Track F3B-02: Finite-cluster KKT scMFT and positive-weight Gutzwiller PAV/VAP audit.

Compares matched-parent finite-cluster KKT branches (plus projected thermodynamic 2-site Bloch
QSL parents) under the mandatory ``#27`` positive-weight physical projection gate (``w > 1e-14``)
against exact finite-cluster spin-ED (``cluster_ed_oracle.py``), certifying ``E_ED <= E_VAP <= E_PAV``
and explicitly flagging every unprojected ``eta = -1`` reversal or zero-weight ghost artifact.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import cos, pi, sin, sqrt
from typing import Literal

import numpy as np
import torch
from numpy.typing import NDArray
from scipy.optimize import minimize

from kitaev_mf.domain.constants import G_MATRICES, M_MATRICES, N_MATRICES
from kitaev_mf.domain.lattice import UnitCell, make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.canonical_skew import canonical_skew_schur
from kitaev_mf.services.correlators import compute_gauge_residuals
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.fixed_point import JointAndersonSolver
from kitaev_mf.services.gutzwiller_diagnostics import (
    ZeroPhysicalWeightError,
    compute_gaussian_physical_weight_pfaffian,
    compute_local_gauge_leakage,
    compute_thouless_physical_weight,
    extract_onsite_blocks,
)
from kitaev_mf.services.gutzwiller_projection import build_thouless_data
from kitaev_mf.services.hamiltonian import build_bond_hopping_matrices, build_on_site_matrices
from kitaev_mf.services.phase_stability import analyze_polarized_stability
from kitaev_mf.services.solver import solve_self_consistent_mean_field
from test.oracles.cluster_ed_oracle import (
    ClusterEDResult,
    ClusterOrderLabel,
    PeriodicSpinCluster,
    classify_cluster_covariance_order,
    evaluate_cluster_spin_energy,
    solve_cluster_exact_ed,
)

ClusterOrderSeed = Literal[
    "qsl_fm",
    "qsl_afm",
    "fm_z",
    "fm_111",
    "fm_kkt",
    "neel_z",
    "stripy",
    "zigzag",
    "zigzag_ac",
    "120deg_fm",
    "120deg_afm",
    "kekule_o",
]


@dataclass(frozen=True, slots=True)
class ClusterProjectionBranch:
    """Matched finite-cluster unprojected KKT vs positive-weight exact Gutzwiller PAV outcome."""

    seed_name: str
    order_label: ClusterOrderLabel
    bc_twist: tuple[int, int]
    converged: bool
    max_gauge_residual: float
    mean_local_leakage: float
    e_unproj_per_site: float
    physical_weight: float
    e_proj_per_site: float | None
    is_physical: bool
    is_kkt_admissible: bool
    unproj_below_ed: bool
    status: Literal["physical", "zero_physical_weight", "singular_thouless_chart"]
    parent_origin: Literal["finite_cluster_kkt", "bloch_2site_projected_bound"] = (
        "finite_cluster_kkt"
    )
    bloch_parent_gauge_residual: float | None = None


@dataclass(frozen=True, slots=True)
class ClusterProjectionAuditResult:
    """Full ED + multi-branch KKT + PAV + VAP audit on a finite periodic honeycomb cluster."""

    cluster_name: str
    n_sites: int
    ed: ClusterEDResult
    branches: tuple[ClusterProjectionBranch, ...]
    unprojected_winner: str | None
    unprojected_winner_order: ClusterOrderLabel | None
    unprojected_best_e: float | None
    projected_winner: str | None
    projected_winner_order: ClusterOrderLabel | None
    e_pav_best_per_site: float | None
    e_vap_per_site: float | None
    vap_weight: float | None
    projection_reversal: bool
    zero_weight_rejected_count: int
    sandwich_valid: bool
    projected_winner_origin: Literal["finite_cluster_kkt", "bloch_2site_projected_bound"] | None = (
        None
    )
    bloch_ref_e_pav: float | None = None
    bloch_ref_weight: float | None = None
    bloch_ref_finite_g: float | None = None


def _assemble_cluster_skew_matrix(
    cluster: PeriodicSpinCluster,
    params: ModelParameters,
    omega: NDArray[np.float64],
    lambdas: NDArray[np.float64],
    bc_twist: tuple[int, int],
) -> tuple[NDArray[np.float64], float]:
    """Assemble real skew Majorana matrix A and unprojected eta=-1 energy per site on ``cluster``."""
    n_sites = cluster.n_sites
    mat = np.zeros((4 * n_sites, 4 * n_sites), dtype=np.float64)
    v_blocks = extract_onsite_blocks(omega)
    tr_v_n = np.zeros((n_sites, 3), dtype=np.float64)
    for s in range(n_sites):
        for a in (1, 2, 3):
            tr_v_n[s, a - 1] = float(np.trace(v_blocks[s].T @ N_MATRICES[a]))

    e_ex = 0.0
    for bond in cluster.bonds:
        s_i, s_j = bond.site_i, bond.site_j
        sgn = (float(bc_twist[0]) if bond.wrap_x else 1.0) * (
            float(bc_twist[1]) if bond.wrap_y else 1.0
        )
        j_mat = params.exchange_matrix(bond.bond_type)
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


def _covariance_from_skew(a_mat: NDArray[np.float64]) -> NDArray[np.float64]:
    """Compute zero-temperature Gaussian covariance ``Omega = i sgn(i A)`` from real skew ``A``."""
    schur_res = canonical_skew_schur(a_mat)
    m = a_mat.shape[0]
    sigma = np.zeros((m, m), dtype=np.float64)
    for k, eps in enumerate(schur_res.energies):
        if eps > 1e-12:
            sigma[2 * k, 2 * k + 1] = -1.0
            sigma[2 * k + 1, 2 * k] = +1.0
    om = schur_res.Q @ sigma @ schur_res.Q.T
    return np.asarray(0.5 * (om - om.T), dtype=np.float64)


def _make_cluster_seed(
    cluster: PeriodicSpinCluster,
    params: ModelParameters,
    seed_name: ClusterOrderSeed,
    bc_twist: tuple[int, int],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Construct finite-cluster initial ``(omega, lambdas)`` for a named competing phase."""
    n_sites = cluster.n_sites
    om = np.zeros((4 * n_sites, 4 * n_sites), dtype=np.float64)
    lams = np.zeros((n_sites, 3), dtype=np.float64)

    def _set_spins(dirs: NDArray[np.float64]) -> None:
        unit_dirs = np.zeros_like(dirs, dtype=np.float64)
        for s in range(n_sites):
            n = dirs[s] / max(1e-15, float(np.linalg.norm(dirs[s])))
            unit_dirs[s] = n
            om[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = (
                n[0] * M_MATRICES[1] + n[1] * M_MATRICES[2] + n[2] * M_MATRICES[3]
            )
        # Initialize exact local KKT multiplier lambda_s^* = h_eff only when aligned (sigma . h_eff > 0)
        h_eff = np.tile(params.h_vec, (n_sites, 1))
        for bond in cluster.bonds:
            j_mat = params.exchange_matrix(bond.bond_type)
            h_eff[bond.site_i] -= j_mat @ unit_dirs[bond.site_j]
            h_eff[bond.site_j] -= j_mat.T @ unit_dirs[bond.site_i]
        if all(float(np.dot(unit_dirs[s], h_eff[s])) > 1e-12 for s in range(n_sites)):
            lams[:] = h_eff

    if seed_name in ("qsl_fm", "qsl_afm"):
        u_m = -0.52 if seed_name == "qsl_fm" else +0.52
        for bond in cluster.bonds:
            sgn = (float(bc_twist[0]) if bond.wrap_x else 1.0) * (
                float(bc_twist[1]) if bond.wrap_y else 1.0
            )
            blk = np.zeros((4, 4), dtype=np.float64)
            blk[0, 0] = u_m * sgn
            blk[bond.bond_type, bond.bond_type] = 1.0 * sgn
            om[4 * bond.site_i : 4 * bond.site_i + 4, 4 * bond.site_j : 4 * bond.site_j + 4] += blk
            om[4 * bond.site_j : 4 * bond.site_j + 4, 4 * bond.site_i : 4 * bond.site_i + 4] -= (
                blk.T
            )
    elif seed_name == "fm_z":
        _set_spins(np.tile(np.array([0.0, 0.0, 1.0]), (n_sites, 1)))
    elif seed_name == "fm_111":
        _set_spins(np.tile(np.array([1.0, 1.0, 1.0]) / sqrt(3.0), (n_sites, 1)))
    elif seed_name == "fm_kkt":
        rep = analyze_polarized_stability(params, eta=-1.0)
        _set_spins(np.tile(rep.sigma_pauli_eq, (n_sites, 1)))
        lams[:] = rep.lambda_kmf_star[None, :]
    elif seed_name == "neel_z":
        dirs = np.array(
            [[0.0, 0.0, 1.0 if p == 0 else -1.0] for p in cluster.sublattice_parity],
            dtype=np.float64,
        )
        _set_spins(dirs)
    elif seed_name in ("stripy", "zigzag", "zigzag_ac"):
        if cluster.stripe_parity is None:
            raise ValueError(f"Cluster {cluster.name} does not support x-stripe/zigzag parity.")
        n_base = (
            np.array([cos(0.55), -sin(0.55) / sqrt(2.0), -sin(0.55) / sqrt(2.0)])
            if seed_name == "zigzag_ac"
            else np.array([1.0, 0.0, 0.0], dtype=np.float64)
        )
        dirs = np.zeros((n_sites, 3), dtype=np.float64)
        for s in range(n_sites):
            p_x = 1.0 if cluster.stripe_parity[s] == 0 else -1.0
            p_ab = 1.0 if cluster.sublattice_parity[s] == 0 else -1.0
            sgn = p_x if seed_name != "stripy" else p_x * p_ab
            dirs[s] = sgn * n_base
        _set_spins(dirs)
    elif seed_name in ("120deg_fm", "120deg_afm"):
        if cluster.sqrt3_coset is None:
            raise ValueError(f"Cluster {cluster.name} does not support sqrt(3) 120-deg order.")
        e1 = np.array([1.0, -1.0, 0.0]) / sqrt(2.0)
        e2 = np.array([1.0, 1.0, -2.0]) / sqrt(6.0)
        dirs = np.zeros((n_sites, 3), dtype=np.float64)
        for s in range(n_sites):
            th = (2.0 * pi * float(cluster.sqrt3_coset[s])) / 3.0
            v = cos(th) * e1 + sin(th) * e2
            if seed_name == "120deg_afm" and cluster.sublattice_parity[s] == 1:
                v = -v
            dirs[s] = v
        _set_spins(dirs)
    elif seed_name == "kekule_o":
        if cluster.sqrt3_coset is None:
            raise ValueError(f"Cluster {cluster.name} does not support sqrt(3) Kekule order.")
        p0_bonds = (
            set(cluster.plaquette0_bond_indices)
            if cluster.plaquette0_bond_indices is not None
            else None
        )
        for b_idx, bond in enumerate(cluster.bonds):
            sgn = (float(bc_twist[0]) if bond.wrap_x else 1.0) * (
                float(bc_twist[1]) if bond.wrap_y else 1.0
            )
            if p0_bonds is not None:
                in_p0 = b_idx in p0_bonds
            else:
                in_p0 = cluster.sqrt3_coset[bond.site_i] != cluster.sqrt3_coset[bond.site_j]
            scale = 1.30 if in_p0 else 0.70
            blk = np.zeros((4, 4), dtype=np.float64)
            blk[0, 0] = -0.52 * scale * sgn
            blk[bond.bond_type, bond.bond_type] = min(1.0, scale) * sgn
            om[4 * bond.site_i : 4 * bond.site_i + 4, 4 * bond.site_j : 4 * bond.site_j + 4] += blk
            om[4 * bond.site_j : 4 * bond.site_j + 4, 4 * bond.site_i : 4 * bond.site_i + 4] -= (
                blk.T
            )
    return np.asarray(0.5 * (om - om.T), dtype=np.float64), lams


def _solve_cluster_kkt(
    cluster: PeriodicSpinCluster,
    params: ModelParameters,
    om_init: NDArray[np.float64],
    lam_init: NDArray[np.float64],
    bc_twist: tuple[int, int],
    *,
    max_iter: int = 120,
    tol: float = 1e-10,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], float, bool, float]:
    """Converge finite-cluster KKT scMFT using DIIS with damped-Picard fallback."""
    m = 4 * cluster.n_sites
    iu = np.triu_indices(m, k=1)

    def _pack(om_m: NDArray[np.float64], lam_m: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.concatenate([om_m[iu], lam_m.ravel()])

    def _unpack(x: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        n_u = iu[0].size
        om_m = np.zeros((m, m), dtype=np.float64)
        om_m[iu] = x[:n_u]
        om_m = om_m - om_m.T
        return om_m, x[n_u:].reshape((cluster.n_sites, 3))

    def _run_loop(
        om0: NDArray[np.float64],
        lam0: NDArray[np.float64],
        *,
        use_diis: bool,
        alpha: float,
        lam_step: float,
        iters: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], float, bool, float]:
        om, lams = om0.copy(), lam0.copy()
        diis = JointAndersonSolver(history_depth=6, reg=1e-9, beta=alpha) if use_diis else None
        converged, max_g, e_unproj = False, 1.0, 0.0
        a_mat = np.zeros((m, m), dtype=np.float64)
        for _ in range(iters):
            a_mat, e_unproj = _assemble_cluster_skew_matrix(cluster, params, om, lams, bc_twist)
            om_new = _covariance_from_skew(a_mat)
            g_res = compute_gauge_residuals(extract_onsite_blocks(om_new))
            max_g = float(np.max(np.abs(g_res)))
            if float(np.max(np.abs(om_new - om))) < tol and max_g < tol:
                om = om_new
                a_mat, e_unproj = _assemble_cluster_skew_matrix(cluster, params, om, lams, bc_twist)
                converged = True
                break
            if float(np.max(np.abs(lams))) > 5e2:
                break
            lam_target = lams - lam_step * g_res
            if diis is not None:
                x_next, _ = diis.step(_pack(om, lams), _pack(om_new, lam_target))
                om, lams = _unpack(x_next)
            else:
                om = 0.5 * (
                    ((1.0 - alpha) * om + alpha * om_new) - ((1.0 - alpha) * om + alpha * om_new).T
                )
                lams = lam_target
        return a_mat, om, lams, e_unproj, converged, max_g

    res = _run_loop(om_init, lam_init, use_diis=True, alpha=0.5, lam_step=0.4, iters=max_iter)
    if res[4] and res[5] <= tol:
        return res
    res2 = _run_loop(
        om_init, lam_init, use_diis=False, alpha=0.35, lam_step=0.25, iters=min(120, max_iter)
    )
    return min((res, res2), key=lambda r: (0 if r[4] and r[5] <= tol else 1, r[5]))


def assemble_bloch_state_on_cluster(
    cluster: PeriodicSpinCluster,
    cell: UnitCell,
    params: ModelParameters,
    state: MeanFieldState,
    bc_twist: tuple[int, int],
) -> NDArray[np.float64]:
    """Assemble ``4N x 4N`` cluster Majorana matrix ``A`` from a converged Bloch ``MeanFieldState``."""
    b_mat = build_on_site_matrices(cell, params, state, torch.device("cpu")).numpy()
    a_mat_b = build_bond_hopping_matrices(cell, params, state, torch.device("cpu")).numpy()
    n_sites = cluster.n_sites
    if cell.num_sublattices == 2:
        bt_to_a = {cell.bonds[b].bond_type: a_mat_b[b] for b in range(3)}
        site_map = [cluster.sublattice_parity[s] for s in range(n_sites)]
        bond_a_list = [bt_to_a[b.bond_type] for b in cluster.bonds]
    elif cell.num_sublattices == n_sites and len(cell.bonds) == len(cluster.bonds):
        site_map = list(range(n_sites))
        bond_a_list = [a_mat_b[b] for b in range(len(cluster.bonds))]
    else:
        raise ValueError(
            f"Cannot map {cell.name} ({cell.num_sublattices} sites) directly onto {cluster.name}"
        )
    mat = np.zeros((4 * n_sites, 4 * n_sites), dtype=np.float64)
    for s in range(n_sites):
        mat[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = b_mat[site_map[s]]
    for b_idx, bond in enumerate(cluster.bonds):
        sgn = (float(bc_twist[0]) if bond.wrap_x else 1.0) * (
            float(bc_twist[1]) if bond.wrap_y else 1.0
        )
        a_blk = bond_a_list[b_idx]
        mat[4 * bond.site_i : 4 * bond.site_i + 4, 4 * bond.site_j : 4 * bond.site_j + 4] += (
            sgn * a_blk
        )
        mat[4 * bond.site_j : 4 * bond.site_j + 4, 4 * bond.site_i : 4 * bond.site_i + 4] -= (
            sgn * a_blk.T
        )
    return np.asarray(0.5 * (mat - mat.T), dtype=np.float64)


def _spin_aligned_ref_from_omega(omega: NDArray[np.float64]) -> NDArray[np.int8]:
    """Build spin-aligned Thouless reference bitstring from ``<sigma_s^x>`` (avoids singular x-product charts)."""
    v_blks = extract_onsite_blocks(omega)
    n_s = v_blks.shape[0]
    ref = np.zeros(n_s, dtype=np.int8)
    for s in range(n_s):
        sx_val = 0.5 * float(np.trace(v_blks[s].T @ N_MATRICES[1]))
        ref[s] = 1 if sx_val >= 0.0 else 0
    return ref


def project_bloch_state_onto_cluster(
    cluster: PeriodicSpinCluster,
    cell: UnitCell,
    params: ModelParameters,
    state: MeanFieldState,
    *,
    twists: tuple[tuple[int, int], ...] = ((-1, -1), (-1, 1), (1, -1), (1, 1)),
    weight_tol: float = 1e-14,
    raise_on_zero_weight: bool = False,
) -> tuple[float | None, float, tuple[int, int]]:
    """Project a converged Bloch ``MeanFieldState`` onto a matching finite cluster."""
    best_e: float | None = None
    best_w = 0.0
    best_bc = twists[0]
    for bc in twists:
        a_skew = assemble_bloch_state_on_cluster(cluster, cell, params, state, bc)
        om_bc = _covariance_from_skew(a_skew)
        cand_refs = [_spin_aligned_ref_from_omega(om_bc)]
        td = build_thouless_data(
            a_skew, cluster.n_sites, candidate_refs=cand_refs, allow_zero_mode=True
        )
        if td is None:
            continue
        psi, w_th = compute_thouless_physical_weight(td[0], td[1], weight_tol=weight_tol)
        if w_th > weight_tol:
            e_p = evaluate_cluster_spin_energy(cluster, params, psi)
            if best_e is None or e_p < best_e:
                best_e, best_w, best_bc = e_p, w_th, bc
        else:
            best_w = max(best_w, w_th)
    if best_e is None and raise_on_zero_weight:
        raise ZeroPhysicalWeightError(best_w, weight_tol, context=f"{cluster.name}/{cell.name}")
    return best_e, best_w, best_bc


def _run_cluster_vap(
    cluster: PeriodicSpinCluster,
    params: ModelParameters,
    best_a_mat: NDArray[np.float64],
    best_pav: float,
    best_bc: tuple[int, int],
    *,
    weight_tol: float = 1e-14,
    vap_maxiter: int = 35,
) -> tuple[float, float | None]:
    """Optimize compact positive-weight VAP family around ``best_a_mat`` certifying E_VAP <= E_PAV."""
    n_sites = cluster.n_sites
    base_ref = _spin_aligned_ref_from_omega(_covariance_from_skew(best_a_mat))
    h_norm = float(np.linalg.norm(params.h_vec))
    p_dir = (
        params.h_vec / h_norm
        if h_norm > 1e-12
        else np.array([1.0, 1.0, 1.0], dtype=np.float64) / sqrt(3.0)
    )
    b_spin = np.zeros_like(best_a_mat)
    m_pol = p_dir[0] * M_MATRICES[1] + p_dir[1] * M_MATRICES[2] + p_dir[2] * M_MATRICES[3]
    for s in range(n_sites):
        b_spin[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = -m_pol

    b_hop = np.zeros_like(best_a_mat)
    p0_bonds = (
        set(cluster.plaquette0_bond_indices)
        if cluster.plaquette0_bond_indices is not None
        else None
    )
    for b_idx, bond in enumerate(cluster.bonds):
        sgn = (float(best_bc[0]) if bond.wrap_x else 1.0) * (
            float(best_bc[1]) if bond.wrap_y else 1.0
        )
        # On 6-site sqrt(3) cluster use true oriented p0 hexagon perimeter; else uniform matter-gauge ratio
        if p0_bonds is not None:
            mod = 1.0 if b_idx in p0_bonds else -1.0
        elif cluster.sqrt3_coset is not None:
            mod = (
                1.0
                if cluster.sqrt3_coset[bond.site_i] != cluster.sqrt3_coset[bond.site_j]
                else -1.0
            )
        else:
            mod = 1.0
        blk = np.zeros((4, 4), dtype=np.float64)
        blk[0, 0] = mod * sgn
        blk[bond.bond_type, bond.bond_type] = -0.5 * mod * sgn
        b_hop[4 * bond.site_i : 4 * bond.site_i + 4, 4 * bond.site_j : 4 * bond.site_j + 4] += blk
        b_hop[4 * bond.site_j : 4 * bond.site_j + 4, 4 * bond.site_i : 4 * bond.site_i + 4] -= blk.T

    def _vap_obj(theta: NDArray[np.float64]) -> float:
        a_try = best_a_mat + float(theta[0]) * b_spin + float(theta[1]) * b_hop
        td_t = build_thouless_data(
            0.5 * (a_try - a_try.T), n_sites, candidate_refs=[base_ref], allow_zero_mode=True
        )
        if td_t is None:
            return 1e6
        psi_t, w_t = compute_thouless_physical_weight(td_t[0], td_t[1], weight_tol=weight_tol)
        if w_t <= weight_tol:
            return 1e6
        return evaluate_cluster_spin_energy(cluster, params, psi_t)

    opt = minimize(
        _vap_obj,
        x0=np.zeros(2, dtype=np.float64),
        method="Nelder-Mead",
        options={"maxiter": vap_maxiter, "xatol": 1e-3, "fatol": 1e-5},
    )
    if float(opt.fun) <= best_pav:
        a_opt = best_a_mat + float(opt.x[0]) * b_spin + float(opt.x[1]) * b_hop
        td_opt = build_thouless_data(
            0.5 * (a_opt - a_opt.T), n_sites, candidate_refs=[base_ref], allow_zero_mode=True
        )
        if td_opt is not None:
            _, w_opt = compute_thouless_physical_weight(td_opt[0], td_opt[1], weight_tol=weight_tol)
            if w_opt > weight_tol:
                return float(opt.fun), float(w_opt)
    td_base = build_thouless_data(
        best_a_mat, n_sites, candidate_refs=[base_ref], allow_zero_mode=True
    )
    w_base = None
    if td_base is not None:
        _, w_b = compute_thouless_physical_weight(td_base[0], td_base[1], weight_tol=weight_tol)
        w_base = float(w_b)
    return float(best_pav), w_base


def audit_cluster_projection_competition(
    cluster: PeriodicSpinCluster,
    params: ModelParameters,
    *,
    seed_branches: tuple[ClusterOrderSeed, ...] | None = None,
    twists: tuple[tuple[int, int], ...] = ((-1, -1), (-1, 1), (1, -1), (1, 1)),
    include_bloch_2site_qsl: bool = True,
    weight_tol: float = 1e-14,
    kkt_tol: float = 1e-10,
    run_vap: bool = True,
    vap_maxiter: int = 35,
) -> ClusterProjectionAuditResult:
    """Audit exact ED, finite-cluster KKT scMFT, positive-weight PAV, and VAP ordering."""
    ed_res = solve_cluster_exact_ed(cluster, params)
    n_sites = cluster.n_sites

    if seed_branches is None:
        base_list: list[ClusterOrderSeed] = ["qsl_fm", "qsl_afm", "fm_z", "fm_111", "neel_z"]
        if float(np.linalg.norm(params.h_vec)) > 1e-12:
            base_list.append("fm_kkt")
        if cluster.stripe_parity is not None:
            base_list.extend(["stripy", "zigzag", "zigzag_ac"])
        if cluster.sqrt3_coset is not None:
            base_list.extend(["120deg_fm", "120deg_afm", "kekule_o"])
        seed_branches = tuple(base_list)

    branches: list[ClusterProjectionBranch] = []
    best_pav: float | None = None
    best_a_mat: NDArray[np.float64] | None = None
    best_bc_for_vap: tuple[int, int] = twists[0]

    for s_name in seed_branches:
        cand_twists = twists if s_name in ("qsl_fm", "qsl_afm", "kekule_o") else (twists[0],)
        best_rec: ClusterProjectionBranch | None = None
        best_a: NDArray[np.float64] | None = None
        for bc in cand_twists:
            om0, lam0 = _make_cluster_seed(cluster, params, s_name, bc)
            a_mat, om, _lams, e_unproj, conv, max_g = _solve_cluster_kkt(
                cluster, params, om0, lam0, bc, tol=kkt_tol
            )
            leak = compute_local_gauge_leakage(om)
            ord_lbl = classify_cluster_covariance_order(cluster, om)
            w_pf = compute_gaussian_physical_weight_pfaffian(om) if n_sites <= 8 else None
            cand_refs = [_spin_aligned_ref_from_omega(om)]
            td = build_thouless_data(a_mat, n_sites, candidate_refs=cand_refs, allow_zero_mode=True)
            e_proj: float | None = None
            w_val = 0.0 if w_pf is None else w_pf
            status: Literal["physical", "zero_physical_weight", "singular_thouless_chart"] = (
                "zero_physical_weight"
            )
            if td is not None:
                psi, w_th = compute_thouless_physical_weight(td[0], td[1], weight_tol=weight_tol)
                w_val = w_th if w_pf is None else min(w_pf, w_th)
                if w_val > weight_tol:
                    e_proj = evaluate_cluster_spin_energy(cluster, params, psi)
                    status = "physical"
            elif w_pf is not None and w_pf > weight_tol:
                status = "singular_thouless_chart"

            rec = ClusterProjectionBranch(
                seed_name=s_name,
                order_label=ord_lbl,
                bc_twist=bc,
                converged=conv,
                max_gauge_residual=max_g,
                mean_local_leakage=leak.mean_leakage,
                e_unproj_per_site=e_unproj,
                physical_weight=float(w_val),
                e_proj_per_site=e_proj,
                is_physical=bool(w_val > weight_tol and e_proj is not None),
                is_kkt_admissible=bool(conv and max_g <= kkt_tol),
                unproj_below_ed=bool(e_unproj < ed_res.e_ed_per_site - 1e-8),
                status=status,
                parent_origin="finite_cluster_kkt",
                bloch_parent_gauge_residual=None,
            )
            if best_rec is None:
                best_rec, best_a = rec, a_mat
            elif (
                rec.is_kkt_admissible
                and rec.is_physical
                and (
                    not (best_rec.is_kkt_admissible and best_rec.is_physical)
                    or float(rec.e_proj_per_site or 0.0) < float(best_rec.e_proj_per_site or 0.0)
                )
            ):
                best_rec, best_a = rec, a_mat
            elif (not best_rec.is_physical) and rec.e_unproj_per_site < best_rec.e_unproj_per_site:
                best_rec, best_a = rec, a_mat

        assert best_rec is not None and best_a is not None
        branches.append(best_rec)
        if (
            best_rec.is_kkt_admissible
            and best_rec.is_physical
            and best_rec.e_proj_per_site is not None
        ):
            if best_pav is None or best_rec.e_proj_per_site < best_pav:
                best_pav = best_rec.e_proj_per_site
                best_a_mat = best_a.copy()
                best_bc_for_vap = best_rec.bc_twist

    # Optionally project converged thermodynamic 2-site Bloch QSL parents onto cluster.
    # Record actual finite-cluster gauge residual separately from the Bloch-parent residual; only
    # admit to KKT pools if the finite-torus covariance itself satisfies <= kkt_tol, while keeping
    # positive-weight Bloch projections available as variational spin-Hilbert upper bounds.
    bloch_ref_e_pav: float | None = None
    bloch_ref_weight: float | None = None
    bloch_ref_finite_g: float | None = None
    if include_bloch_2site_qsl:
        cell2 = make_honeycomb_2site()
        cfg2 = SolverConfig(
            k_grid_shape=(10, 10),
            max_iterations=100,
            tol_correlator=1e-10,
            tol_gauge=1e-10,
            method="diis",
            mixing_alpha=0.5,
        )
        for tag, u_m in (("bloch_2site_qsl_fm", -0.52), ("bloch_2site_qsl_afm", +0.52)):
            st2, met2 = solve_self_consistent_mean_field(
                cell2, params, MeanFieldState.from_pure_kitaev(cell2, 1.0, u_m), cfg2
            )
            if not (met2.converged and met2.final_gauge_residual <= kkt_tol):
                continue
            e_u2 = compute_gaussian_energy(st2, cell2, params).per_site
            e_p2, w_p2, bc2 = project_bloch_state_onto_cluster(
                cluster, cell2, params, st2, twists=twists, weight_tol=weight_tol
            )
            a_b2 = assemble_bloch_state_on_cluster(cluster, cell2, params, st2, bc2)
            om_b2 = _covariance_from_skew(a_b2)
            leak2 = compute_local_gauge_leakage(om_b2)
            g_fin_b2 = float(np.max(np.abs(compute_gauge_residuals(extract_onsite_blocks(om_b2)))))
            ord2 = classify_cluster_covariance_order(cluster, om_b2)
            is_fin_kkt = bool(g_fin_b2 <= kkt_tol)
            is_phys_b2 = bool(w_p2 > weight_tol and e_p2 is not None)
            rec2 = ClusterProjectionBranch(
                seed_name=tag,
                order_label=ord2,
                bc_twist=bc2,
                converged=True,
                max_gauge_residual=g_fin_b2,
                mean_local_leakage=leak2.mean_leakage,
                e_unproj_per_site=float(e_u2),
                physical_weight=float(w_p2),
                e_proj_per_site=e_p2,
                is_physical=is_phys_b2,
                is_kkt_admissible=is_fin_kkt,
                unproj_below_ed=bool(e_u2 < ed_res.e_ed_per_site - 1e-8),
                status="physical" if is_phys_b2 else "zero_physical_weight",
                parent_origin="bloch_2site_projected_bound",
                bloch_parent_gauge_residual=float(met2.final_gauge_residual),
            )
            branches.append(rec2)
            if (
                is_phys_b2
                and e_p2 is not None
                and (bloch_ref_e_pav is None or e_p2 < bloch_ref_e_pav)
            ):
                bloch_ref_e_pav = e_p2
                bloch_ref_weight = float(w_p2)
                bloch_ref_finite_g = g_fin_b2
            if (
                is_fin_kkt
                and is_phys_b2
                and e_p2 is not None
                and (best_pav is None or e_p2 < best_pav)
            ):
                best_pav = e_p2
                best_a_mat = a_b2.copy()
                best_bc_for_vap = bc2

    kkt_pool = [b for b in branches if b.is_kkt_admissible]
    best_unproj_rec = min(kkt_pool, key=lambda b: b.e_unproj_per_site) if kkt_pool else None
    phys_pool = [b for b in kkt_pool if b.is_physical and b.e_proj_per_site is not None]
    best_proj_rec = (
        min(phys_pool, key=lambda b: float(b.e_proj_per_site or 0.0)) if phys_pool else None
    )

    e_vap: float | None = None
    vap_w: float | None = None
    if run_vap and best_a_mat is not None and best_pav is not None:
        e_vap, vap_w = _run_cluster_vap(
            cluster,
            params,
            best_a_mat,
            best_pav,
            best_bc_for_vap,
            weight_tol=weight_tol,
            vap_maxiter=vap_maxiter,
        )

    zero_rej = sum(1 for b in branches if b.is_kkt_admissible and not b.is_physical)
    unproj_winner_name = best_unproj_rec.seed_name if best_unproj_rec is not None else None
    unproj_winner_ord = best_unproj_rec.order_label if best_unproj_rec is not None else None
    unproj_best_e = best_unproj_rec.e_unproj_per_site if best_unproj_rec is not None else None
    proj_winner_name = best_proj_rec.seed_name if best_proj_rec is not None else None
    proj_winner_ord = best_proj_rec.order_label if best_proj_rec is not None else None
    proj_winner_origin = best_proj_rec.parent_origin if best_proj_rec is not None else None
    proj_reversal = False
    if best_unproj_rec is None or proj_winner_name is None or not best_unproj_rec.is_physical:
        proj_reversal = True
    elif best_unproj_rec.e_proj_per_site is not None and best_pav is not None:
        proj_reversal = (best_unproj_rec.e_proj_per_site - best_pav) > 1e-5

    sandwich_ok = bool(
        best_pav is not None
        and (ed_res.e_ed_per_site <= best_pav + 1e-10)
        and (e_vap is None or (ed_res.e_ed_per_site <= e_vap + 1e-10 and e_vap <= best_pav + 1e-10))
    )

    return ClusterProjectionAuditResult(
        cluster_name=cluster.name,
        n_sites=n_sites,
        ed=ed_res,
        branches=tuple(branches),
        unprojected_winner=unproj_winner_name,
        unprojected_winner_order=unproj_winner_ord,
        unprojected_best_e=unproj_best_e,
        projected_winner=proj_winner_name,
        projected_winner_order=proj_winner_ord,
        e_pav_best_per_site=best_pav,
        e_vap_per_site=e_vap,
        vap_weight=vap_w,
        projection_reversal=proj_reversal,
        zero_weight_rejected_count=zero_rej,
        sandwich_valid=sandwich_ok,
        projected_winner_origin=proj_winner_origin,
        bloch_ref_e_pav=bloch_ref_e_pav,
        bloch_ref_weight=bloch_ref_weight,
        bloch_ref_finite_g=bloch_ref_finite_g,
    )


__all__ = [
    "ClusterOrderSeed",
    "ClusterProjectionAuditResult",
    "ClusterProjectionBranch",
    "assemble_bloch_state_on_cluster",
    "audit_cluster_projection_competition",
    "project_bloch_state_onto_cluster",
]
