"""Unit tests for Track F3B-01: 4-sublattice Klein duality, -J > 0 stability, and RPA chi(q).

Verifies:
1. Exact 4-sublattice Klein duality (K, J) <-> (K + 2J, -J) on rectangular_4site and
   supercell(2, 2): FM <-> Stripy, Neel <-> Zigzag, self-dual J=0 & anti-symmetric K=-J &
   hidden-SU(2) K=-2J points, converged 4-site scMFT, exact 8-site periodic spin-ED, and
   exact 4-site open honeycomb-star Fock spectrum invariance (< 1e-12).
2. Exact polarized-limit KKT multiplier lambda* = -h_eff, Bloch-sphere saturation ||m||_2 = 1/2,
   exact -J > 0 gauge stability vs det(J) < 0 indefiniteness trap, and AFM interior minimum.
3. Momentum-resolved static RPA chi_MF(q): C_3 and inversion symmetry (< 1e-12), exact Gamma
   match against response.py uniform susceptibility (< 1e-6), exact M-point match against
   4-site folded finite difference (< 1e-10), and instability detection (Gamma, M, K).
"""

from __future__ import annotations

from math import sqrt
from typing import Literal

import numpy as np
import pytest
import torch
from numpy.typing import NDArray

from kitaev_mf.domain.constants import N_MATRICES
from kitaev_mf.domain.lattice import (
    make_honeycomb_2site,
    make_honeycomb_4site_rectangular,
    make_honeycomb_supercell,
)
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.correlators import (
    compute_correlators_from_bloch,
    compute_gauge_residuals,
)
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian
from kitaev_mf.services.observables import compute_sublattice_magnetizations
from kitaev_mf.services.phase_stability import (
    analyze_polarized_stability,
    apply_klein_duality_state,
    build_exact_polarized_kkt_state,
    classify_instability_wavevector,
    compute_rpa_susceptibility_at_q,
    klein_dual_parameters,
    make_magnetic_order_seed,
    scan_rpa_brillouin_zone,
    verify_klein_duality_invariance,
)
from kitaev_mf.services.projection_oracles import build_fock_spin_hamiltonian
from kitaev_mf.services.response import evaluate_thermodynamic_susceptibility
from kitaev_mf.services.solver import solve_self_consistent_mean_field


def _build_spin_ed_hamiltonian(
    n_sites: int,
    bonds: list[tuple[int, int, int]],
    k_val: float,
    j_val: float,
) -> NDArray[np.complex128]:
    """Assemble exact 2^N x 2^N Kitaev-Heisenberg Pauli spin Hamiltonian."""
    dim = 1 << n_sites
    i2 = np.eye(2, dtype=np.complex128)
    paulis = (
        np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128),
        np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128),
        np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128),
    )

    def _site_op(site: int, comp: int) -> NDArray[np.complex128]:
        op = np.array([[1.0 + 0.0j]], dtype=np.complex128)
        for s in range(n_sites):
            op = np.asarray(np.kron(op, paulis[comp] if s == site else i2), dtype=np.complex128)
        return op

    ops = [[_site_op(s, c) for c in range(3)] for s in range(n_sites)]
    h_mat = np.zeros((dim, dim), dtype=np.complex128)
    params = ModelParameters(K=k_val, J=j_val)
    for i, j, bt in bonds:
        j_ten = params.exchange_matrix(bt)
        for a in range(3):
            if j_ten[a, a] != 0.0:
                h_mat += float(j_ten[a, a]) * (ops[i][a] @ ops[j][a])
    return np.asarray(0.5 * (h_mat + h_mat.conj().T), dtype=np.complex128)


def test_klein_duality_exact_order_mapping_and_scmft_invariance() -> None:
    """Verify exact Klein duality on 4-site rectangular and 2x2 supercell across FM/Stripy/Neel/Zigzag."""
    for cell in (make_honeycomb_4site_rectangular(), make_honeycomb_supercell(2, 2)):
        # FM <-> Stripy at J < 0
        st_fm = make_magnetic_order_seed(cell, "fm", axis="z")
        ver_fm = verify_klein_duality_invariance(cell, k_val=-1.0, j_val=-0.35, state=st_fm)
        assert ver_fm.order_orig == "fm"
        assert ver_fm.order_dual == "stripy"
        assert ver_fm.energy_diff < 1e-12
        assert ver_fm.max_spectral_diff < 1e-12
        assert ver_fm.fixed_point_equivariance_err < 1e-12

        # Neel <-> Zigzag at J > 0
        st_neel = make_magnetic_order_seed(cell, "neel", axis="z")
        ver_neel = verify_klein_duality_invariance(cell, k_val=-1.0, j_val=0.35, state=st_neel)
        assert ver_neel.order_orig == "neel"
        assert ver_neel.order_dual == "zigzag"
        assert ver_neel.energy_diff < 1e-12
        assert ver_neel.max_spectral_diff < 1e-12
        assert ver_neel.fixed_point_equivariance_err < 1e-12

        # Involution T_Klein^2 == Id
        st_back = apply_klein_duality_state(ver_fm.state_dual, cell)
        assert np.allclose(st_back.U, st_fm.U, atol=1e-14)
        assert np.allclose(st_back.V, st_fm.V, atol=1e-14)
        assert np.allclose(st_back.lambdas, st_fm.lambdas, atol=1e-14)

        # Self-dual fixed point J = 0 (pure Kitaev QSL)
        st_qsl = MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=-0.5248645)
        ver_j0 = verify_klein_duality_invariance(cell, k_val=-1.0, j_val=0.0, state=st_qsl)
        assert np.isclose(ver_j0.k_dual, -1.0, atol=1e-15)
        assert np.isclose(ver_j0.j_dual, 0.0, atol=1e-15)
        assert ver_j0.energy_diff < 1e-12
        assert ver_j0.max_spectral_diff < 1e-12

        # Anti-symmetric Klein self-dual ray K = -J: (-J, J) <-> (+J, -J)
        ver_kmj = verify_klein_duality_invariance(cell, k_val=-0.7, j_val=0.7, state=st_neel)
        assert np.isclose(ver_kmj.k_dual, +0.7, atol=1e-15)
        assert np.isclose(ver_kmj.j_dual, -0.7, atol=1e-15)
        assert ver_kmj.energy_diff < 1e-12
        assert ver_kmj.max_spectral_diff < 1e-12

        # Hidden-SU(2) exact Stripy point K = -2J -> pure FM Heisenberg (K_dual=0, J_dual=-J)
        st_stripy = make_magnetic_order_seed(cell, "stripy", axis="z")
        ver_su2 = verify_klein_duality_invariance(cell, k_val=-2.0, j_val=1.0, state=st_stripy)
        assert np.isclose(ver_su2.k_dual, 0.0, atol=1e-15)
        assert np.isclose(ver_su2.j_dual, -1.0, atol=1e-15)
        assert ver_su2.order_dual == "fm"
        assert np.isclose(ver_su2.energy_orig_per_site, -1.5, atol=1e-13)
        assert ver_su2.energy_diff < 1e-13

    # Full converged 4-site scMFT invariance on rectangular_4site
    cell4 = make_honeycomb_4site_rectangular()
    cfg = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=80,
        tol_correlator=1e-11,
        tol_gauge=1e-11,
        method="diis",
    )
    p1 = ModelParameters(K=-1.0, J=0.2)
    p2 = klein_dual_parameters(p1)
    s1_init = MeanFieldState.from_pure_kitaev(cell4, u_gauge=1.0, u_matter=-0.52)
    s1_conv, m1 = solve_self_consistent_mean_field(cell4, p1, s1_init, cfg)
    s2_init = apply_klein_duality_state(s1_conv, cell4)
    s2_conv, m2 = solve_self_consistent_mean_field(cell4, p2, s2_init, cfg)
    assert m1.converged and m2.converged
    e1 = compute_gaussian_energy(s1_conv, cell4, p1).per_site
    e2 = compute_gaussian_energy(s2_conv, cell4, p2).per_site
    assert abs(e1 - e2) < 1e-12

    # Non-zero Gamma/h rejected cleanly by klein_dual_parameters
    with pytest.raises(ValueError, match="Gamma"):
        klein_dual_parameters(ModelParameters(K=-1.0, Gamma=0.1))
    with pytest.raises(ValueError, match="h == 0"):
        klein_dual_parameters(ModelParameters(K=-1.0, h=(0.1, 0.0, 0.0)))


def test_klein_duality_exact_ed_and_fock_small_cluster_spectra() -> None:
    """Verify full-spectrum Klein duality on 8-site periodic 2x2 ED and 4-site open star Fock."""
    # 1. Exact 8-site periodic 2x2 supercell spin-ED (dim = 2^8 = 256)
    cell8 = make_honeycomb_supercell(2, 2)
    bonds8 = [(b.sublattice_i, b.sublattice_j, b.bond_type) for b in cell8.bonds]
    for k_val, j_val in [(-1.0, 0.37), (-1.0, -0.45), (-0.8, 0.8), (-2.0, 1.0)]:
        h_orig = _build_spin_ed_hamiltonian(8, bonds8, k_val, j_val)
        h_dual = _build_spin_ed_hamiltonian(8, bonds8, k_val + 2.0 * j_val, -j_val)
        e_orig = np.linalg.eigvalsh(h_orig)
        e_dual = np.linalg.eigvalsh(h_dual)
        assert float(np.max(np.abs(e_orig - e_dual))) < 1e-12

    # 2. Exact 4-site open honeycomb star (central site 0 connected via z, x, y to 1, 2, 3)
    #    in full 2^{2*4} = 256-dim Majorana Fock space (eta = -1)
    k_val, j_val = -1.0, 0.42
    p_orig = ModelParameters(K=k_val, J=j_val)
    p_dual = klein_dual_parameters(p_orig)
    star_bonds_orig = [
        (0, 1, p_orig.exchange_matrix(3)),
        (0, 2, p_orig.exchange_matrix(1)),
        (0, 3, p_orig.exchange_matrix(2)),
    ]
    star_bonds_dual = [
        (0, 1, p_dual.exchange_matrix(3)),
        (0, 2, p_dual.exchange_matrix(1)),
        (0, 3, p_dual.exchange_matrix(2)),
    ]
    hf_orig = build_fock_spin_hamiltonian(4, star_bonds_orig, eta=-1.0)
    hf_dual = build_fock_spin_hamiltonian(4, star_bonds_dual, eta=-1.0)
    assert float(np.max(np.abs(np.linalg.eigvalsh(hf_orig) - np.linalg.eigvalsh(hf_dual)))) < 1e-12


def test_polarized_stability_neg_j_positive_definite_and_kkt_multiplier() -> None:
    """Verify exact -J > 0 stability, det(J) < 0 indefiniteness trap, and lambda* = -h_eff."""
    cell = make_honeycomb_2site()

    # 1. Stable ferromagnetic Kitaev + Gamma + Gamma' + [111] field
    h_mag = 0.6
    comp = h_mag / sqrt(3.0)
    p_stab = ModelParameters(K=-1.0, J=-0.05, Gamma=0.2, Gamma_prime=-0.05, h=(comp, comp, comp))
    st_pol, rep = build_exact_polarized_kkt_state(cell, p_stab)

    assert rep.is_gauge_stable is True
    assert rep.det_negative_but_indefinite is False
    assert rep.is_bloch_boundary_saturated is True
    assert np.isclose(float(np.linalg.norm(rep.m_spin_eq)), 0.5, atol=1e-14)
    assert np.allclose(rep.lambda_v2_star, -rep.h_eff_spin, atol=1e-14)
    assert np.allclose(rep.lambda_kmf_star, 0.5 * rep.h_eff_spin, atol=1e-14)
    assert rep.tangent_hessian_min_eig > 0.0

    # Exact [111] saturated energy formula: f_pol = -|h| + 0.5 * (3J + K + 2*Gamma + 4*Gamma')
    expected_e = -h_mag + 0.5 * (3.0 * (-0.05) + (-1.0) + 2.0 * 0.2 + 4.0 * (-0.05))
    assert np.isclose(rep.energy_per_site_pauli, expected_e, atol=1e-13)
    assert np.isclose(
        compute_gaussian_energy(st_pol, cell, p_stab).per_site, expected_e, atol=1e-13
    )

    # Verify exact fixed-point self-consistency of build_exact_polarized_kkt_state in Bloch solver!
    k_grid = cell.make_k_grid(6, 6)
    h_k = build_bloch_hamiltonian(k_grid, cell, p_stab, st_pol)
    u_out, v_out = compute_correlators_from_bloch(h_k, cell, k_grid)
    assert float(np.max(np.abs(u_out - st_pol.U))) < 1e-14
    assert float(np.max(np.abs(v_out - st_pol.V))) < 1e-14
    assert float(np.max(np.abs(compute_gauge_residuals(v_out)))) < 1e-14

    # 2. Exact stability window: for K=-1, J=0, Gp=0 -> Gamma in (-1.0, +0.5)
    rep_k = analyze_polarized_stability(ModelParameters(K=-1.0, Gamma=0.49, h=(comp, comp, comp)))
    assert rep_k.is_gauge_stable is True
    assert rep_k.gamma_stability_window == pytest.approx((-1.0, 0.5))
    rep_cross = analyze_polarized_stability(
        ModelParameters(K=-1.0, Gamma=0.51, h=(comp, comp, comp))
    )
    assert rep_cross.is_gauge_stable is False

    # 3. Sec. 4.2 counterexample: det(J) < 0 while -J is INDEFINITE (K=-1, Gamma=-1.2)
    rep_trap = analyze_polarized_stability(
        ModelParameters(K=-1.0, Gamma=-1.2, h=(comp, comp, comp))
    )
    assert rep_trap.det_j_spin < 0.0
    assert rep_trap.is_gauge_stable is False
    assert rep_trap.det_negative_but_indefinite is True
    assert float(np.min(rep_trap.gauge_hessian_eigenvalues)) < 0.0

    # 4. Antiferromagnetic interior minimum: J_coord > 0 and ||J^{-1} h|| < 1/2
    rep_afm = analyze_polarized_stability(ModelParameters(K=0.0, J=1.0, h=(0.15, 0.1, 0.05)))
    assert rep_afm.is_gauge_stable is False
    assert rep_afm.is_bloch_boundary_saturated is False
    assert float(np.linalg.norm(rep_afm.m_spin_eq)) < 0.5
    assert np.allclose(
        rep_afm.j_coord_spin @ rep_afm.m_spin_eq, 2.0 * np.array([0.15, 0.1, 0.05]), atol=1e-13
    )
    assert np.allclose(rep_afm.h_eff_spin, np.zeros(3), atol=1e-13)


def test_rpa_susceptibility_symmetry_uniform_and_m_point_oracles() -> None:
    """Verify C3/inversion symmetry, Gamma match vs response.py, and M-point 4-site folded oracle."""
    cell2 = make_honeycomb_2site()
    cfg = SolverConfig(
        k_grid_shape=(10, 10),
        max_iterations=120,
        tol_correlator=1e-11,
        tol_gauge=1e-11,
        method="diis",
    )

    # 1. Exact uniform susceptibility match at Gamma against response.py (non-Kitaev K, J, Gamma, h)
    p_gen = ModelParameters(K=-1.0, J=0.05, Gamma=0.1, h=(0.06, 0.04, 0.05))
    st_gen, met_gen = solve_self_consistent_mean_field(
        cell2, p_gen, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg
    )
    assert met_gen.converged
    chi_fd_xx = evaluate_thermodynamic_susceptibility(
        cell2, p_gen, h_dir=0, delta=1e-4, config=cfg, initial_state=st_gen
    )
    rpa_g = compute_rpa_susceptibility_at_q((0.0, 0.0), p_gen, st_gen, k_grid_shape=(10, 10))
    c6 = rpa_g.chi_rpa_spin
    chi_rpa_xx = float((c6[0, 0] + c6[0, 3] + c6[3, 0] + c6[3, 3]).real)
    assert abs(chi_rpa_xx - chi_fd_xx) < 1e-6

    # 2. Exact C_3 rotational symmetry across M_1, M_2, M_3 and inversion chi(q) = chi(-q)^T
    p_kj = ModelParameters(K=-1.0, J=0.15)
    st_kj, met_kj = solve_self_consistent_mean_field(
        cell2, p_kj, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg
    )
    assert met_kj.converged
    m_pts = [(0.5, 0.0), (0.0, 0.5), (0.5, 0.5)]
    m_res = [compute_rpa_susceptibility_at_q(q, p_kj, st_kj, k_grid_shape=(10, 10)) for q in m_pts]
    for r in m_res[1:]:
        assert abs(r.fluctuation_hessian_min_eig - m_res[0].fluctuation_hessian_min_eig) < 1e-12
        assert abs(r.spin_rpa_max_eig - m_res[0].spin_rpa_max_eig) < 1e-12

    r_q = compute_rpa_susceptibility_at_q((0.2, 0.3), p_kj, st_kj, k_grid_shape=(10, 10))
    r_mq = compute_rpa_susceptibility_at_q((0.8, 0.7), p_kj, st_kj, k_grid_shape=(10, 10))
    assert float(np.max(np.abs(r_q.chi_rpa_spin - r_mq.chi_rpa_spin.T))) < 1e-13
    assert (
        float(np.max(np.abs(r_q.fluctuation_hessian_eigs - r_mq.fluctuation_hessian_eigs))) < 1e-13
    )

    # 3. Independent non-circular M-point folded 4-site rectangular finite-difference oracle
    cell4 = make_honeycomb_4site_rectangular()
    bt_to_u = {cell2.bonds[b].bond_type: st_kj.U[b] for b in range(3)}
    u4 = np.stack([bt_to_u[bond.bond_type] for bond in cell4.bonds], axis=0)
    st4 = MeanFieldState(U=u4, V=np.zeros((4, 4, 4)), lambdas=np.zeros((4, 3)))
    k_rect = cell4.make_k_grid(8, 8)
    b1_p, b2_p = cell2.reciprocal_vectors
    k_prim_half = (
        np.linalg.solve(np.column_stack([b1_p, b2_p]), cell4.fractional_to_cartesian_k(k_rect).T).T
        % 1.0
    )
    k_prim_all = np.vstack([k_prim_half, (k_prim_half + np.array([0.5, 0.5])) % 1.0])

    h4_0 = build_bloch_hamiltonian(k_rect, cell4, p_kj, st4).numpy()
    dv = np.zeros((16, 16), dtype=np.complex128)
    for s, sgn in ((0, 1.0), (1, 1.0), (2, -1.0), (3, -1.0)):
        dv[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = sgn * 0.5j * N_MATRICES[3]
    eps = 1e-6
    _, vp4 = compute_correlators_from_bloch(torch.from_numpy(h4_0 - eps * dv[None]), cell4, k_rect)
    _, vm4 = compute_correlators_from_bloch(torch.from_numpy(h4_0 + eps * dv[None]), cell4, k_rect)
    sp4, _ = compute_sublattice_magnetizations(MeanFieldState(u4, vp4, np.zeros((4, 3))), cell4)
    sm4, _ = compute_sublattice_magnetizations(MeanFieldState(u4, vm4, np.zeros((4, 3))), cell4)
    chi_m_fd = float(
        0.5
        * (
            (sp4[0, 2] + sp4[1, 2] - sp4[2, 2] - sp4[3, 2])
            - (sm4[0, 2] + sm4[1, 2] - sm4[2, 2] - sm4[3, 2])
        )
        / (2.0 * eps)
    )
    e0, u0 = np.linalg.eigh(build_bloch_hamiltonian(k_prim_all, cell2, p_kj, st_kj).numpy())
    r_m_rpa = compute_rpa_susceptibility_at_q(
        (0.5, 0.5), p_kj, st_kj, include_fock=False, _cached_base=(k_prim_all, e0, u0)
    )
    cb = r_m_rpa.chi_bare_spin
    chi_m_rpa = float((cb[2, 2] + cb[2, 5] + cb[5, 2] + cb[5, 5]).real)
    assert abs(chi_m_rpa - chi_m_fd) < 1e-10


def test_rpa_bz_scan_detects_gamma_m_and_k_instabilities() -> None:
    """Verify RPA BZ scan predicts 2-site Gamma, 4-site M (Stripy/Zigzag), and 6-site K instabilities."""
    cell2 = make_honeycomb_2site()
    cfg = SolverConfig(
        k_grid_shape=(10, 10),
        max_iterations=100,
        tol_correlator=1e-9,
        tol_gauge=1e-9,
        method="diis",
    )

    # 1. Pure Kitaev K=-1: strictly stable everywhere in the BZ
    p_k = ModelParameters(K=-1.0)
    st_k, _ = solve_self_consistent_mean_field(
        cell2, p_k, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg
    )
    scan_k = scan_rpa_brillouin_zone(p_k, st_k, k_grid_shape=(10, 10), q_grid_shape=(6, 6))
    assert scan_k.is_2site_stable_everywhere is True
    assert scan_k.min_fluct_eig_global > 0.15

    # 2. FM Kitaev + AFM J > 0: leading magnetic response peaks at M-point (4-site Stripy)
    p_afm_j = ModelParameters(K=-1.0, J=0.25)
    st_j, _ = solve_self_consistent_mean_field(
        cell2, p_afm_j, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg
    )
    scan_j_spin = scan_rpa_brillouin_zone(
        p_afm_j, st_j, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=False
    )
    assert scan_j_spin.instability_class == "4site_M_zigzag_stripy"
    assert scan_j_spin.spin_instability_class == "4site_M_zigzag_stripy"
    assert scan_j_spin.max_rpa_spin_eig_global > 2.0 * scan_k.max_rpa_spin_eig_global

    # 3. FM Kitaev + Gamma = +0.55 + Gamma' = -0.10: genuine M-point magnetic instability (min_eig < 0)
    p_zz = ModelParameters(K=-1.0, Gamma=0.55, Gamma_prime=-0.10)
    st_zz, _ = solve_self_consistent_mean_field(
        cell2, p_zz, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg
    )
    scan_zz = scan_rpa_brillouin_zone(
        p_zz, st_zz, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=False
    )
    assert scan_zz.is_2site_stable_everywhere is False
    assert scan_zz.min_fluct_eig_global < 0.0
    assert scan_zz.instability_class == "4site_M_zigzag_stripy"

    # 4. FM Kitaev + FM J = -0.20: Gamma-point 2-site FM peak
    p_fm_j = ModelParameters(K=-1.0, J=-0.20)
    st_fm_j, _ = solve_self_consistent_mean_field(
        cell2, p_fm_j, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg
    )
    scan_fm = scan_rpa_brillouin_zone(
        p_fm_j, st_fm_j, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=False
    )
    assert scan_fm.instability_class == "2site_Gamma"

    # 5. FM Kitaev + Gamma = +0.40: K-point 6-site / 120-deg leading instability
    p_gam = ModelParameters(K=-1.0, Gamma=0.40)
    st_gam, _ = solve_self_consistent_mean_field(
        cell2, p_gam, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg
    )
    scan_gam = scan_rpa_brillouin_zone(
        p_gam, st_gam, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=True
    )
    assert scan_gam.instability_class == "6site_K_120deg"
    assert scan_gam.spin_instability_class == "6site_K_120deg"


def _independent_bond_signs(state: MeanFieldState, cell: object) -> dict[int, list[float]]:
    """Compute direct per-bond spin-sign inner products ``m_i . m_j / (|m_i| |m_j|)``."""
    from kitaev_mf.domain.lattice import UnitCell

    assert isinstance(cell, UnitCell)
    sigma_mag, _ = compute_sublattice_magnetizations(state, cell)
    dots: dict[int, list[float]] = {1: [], 2: [], 3: []}
    for bond in cell.bonds:
        si, sj = bond.sublattice_i, bond.sublattice_j
        denom = float(np.linalg.norm(sigma_mag[si]) * np.linalg.norm(sigma_mag[sj]))
        dots[bond.bond_type].append(float(np.dot(sigma_mag[si], sigma_mag[sj]) / denom))
    return dots


def test_issue45_rectangular_klein_domain_and_all_axes_2x2_supercell() -> None:
    """Verify #45 fix: rectangular_4site rejects off-domain axes/states, 2x2 handles all 12."""
    cell4 = make_honeycomb_4site_rectangular()
    cell8 = make_honeycomb_supercell(2, 2)

    # 1. Unsupported x/y Stripy & Zigzag on rectangular_4site must fail closed (never emit Neel/FM)
    bad_orders: tuple[Literal["stripy", "zigzag"], ...] = ("stripy", "zigzag")
    bad_axes: tuple[Literal["x", "y"], ...] = ("x", "y")
    for bad_order in bad_orders:
        for bad_axis in bad_axes:
            with pytest.raises(ValueError, match="rectangular_4site"):
                make_magnetic_order_seed(cell4, bad_order, axis=bad_axis)

    # 2. x/y FM & Neel on rectangular_4site generate genuine FM (+,+,+) / Neel (-,-,-) bond signs,
    #    and rectangular Klein duality rejects O_Z-mixing states (including x/y lambdas).
    for axis in bad_axes:
        st_fm = make_magnetic_order_seed(cell4, "fm", axis=axis)
        fm_dots = _independent_bond_signs(st_fm, cell4)
        assert all(np.allclose(fm_dots[bt], 1.0, atol=1e-12) for bt in (1, 2, 3))

        st_neel = make_magnetic_order_seed(cell4, "neel", axis=axis)
        neel_dots = _independent_bond_signs(st_neel, cell4)
        assert all(np.allclose(neel_dots[bt], -1.0, atol=1e-12) for bt in (1, 2, 3))

        with pytest.raises(ValueError, match="O_Z-block-diagonal"):
            apply_klein_duality_state(st_fm, cell4)
        with pytest.raises(ValueError, match="O_Z-block-diagonal"):
            verify_klein_duality_invariance(cell4, -1.0, -0.25, st_fm, k_grid_shape=(4, 4))

    st_lam_mix = MeanFieldState(
        U=np.zeros((len(cell4.bonds), 4, 4), dtype=np.float64),
        V=np.zeros((cell4.num_sublattices, 4, 4), dtype=np.float64),
        lambdas=np.array([[0.2, 0.0, 0.0]] * 4, dtype=np.float64),
    )
    with pytest.raises(ValueError, match="O_Z-block-diagonal"):
        apply_klein_duality_state(st_lam_mix, cell4)

    # 3. All 12 (order, axis) combinations on supercell(2, 2) match exact bond patterns & Klein duality
    axis_to_bt = {"x": 1, "y": 2, "z": 3}
    all_axes: tuple[Literal["x", "y", "z"], ...] = ("x", "y", "z")
    all_orders: tuple[Literal["fm", "neel", "stripy", "zigzag"], ...] = (
        "fm",
        "neel",
        "stripy",
        "zigzag",
    )
    for ax in all_axes:
        bt_ax = axis_to_bt[ax]
        for order in all_orders:
            st = make_magnetic_order_seed(cell8, order, axis=ax)
            dots = _independent_bond_signs(st, cell8)
            for bt in (1, 2, 3):
                if order == "fm":
                    exp = 1.0
                elif order == "neel":
                    exp = -1.0
                elif order == "stripy":
                    exp = 1.0 if bt == bt_ax else -1.0
                else:
                    exp = -1.0 if bt == bt_ax else 1.0
                assert np.allclose(dots[bt], exp, atol=1e-12)

            ver = verify_klein_duality_invariance(cell8, -1.0, -0.25, st, k_grid_shape=(4, 4))
            assert ver.order_orig == order
            assert ver.energy_diff < 1e-12
            assert ver.max_spectral_diff < 1e-12
            assert ver.fixed_point_equivariance_err < 1e-12


def test_codex_w5_f3_f4_f5_regressions_klein_curvature_and_commensuration() -> None:
    """Verify Codex W5 F3 (odd BZ mesh & NaN guard), F4 (eta=0 & interior minimizer), F5 (q.A cells)."""
    cell4 = make_honeycomb_4site_rectangular()
    cell2 = make_honeycomb_2site()
    st_qsl4 = MeanFieldState.from_pure_kitaev(cell4, u_gauge=1.0, u_matter=-0.52)

    # F3a: odd BZ grid rejected on rectangular_4site (not closed under (1/2, 1/2) twist shift)
    with pytest.raises(ValueError, match="even k_grid_shape"):
        verify_klein_duality_invariance(cell4, -1.0, 0.23, st_qsl4, k_grid_shape=(5, 5))

    # F3b: NaN guard in strict rectangular Klein duality
    u_nan = st_qsl4.U.copy()
    u_nan[0, 0, 1] = float("nan")
    st_nan = MeanFieldState(U=u_nan, V=st_qsl4.V.copy(), lambdas=st_qsl4.lambdas.copy())
    with pytest.raises(ValueError, match="Non-finite"):
        apply_klein_duality_state(st_nan, cell4)

    # F4a: eta = 0 gives zero gauge Hessian [0, 0, 0] -> not strictly gauge stable
    rep_eta0 = analyze_polarized_stability(ModelParameters(K=-1.0, h=(0.1, 0.1, 0.1)), eta=0.0)
    assert np.allclose(rep_eta0.gauge_hessian_eigenvalues, np.zeros(3), atol=1e-15)
    assert rep_eta0.is_gauge_stable is False

    # F4b: interior Bloch-ball minimizer distinguished from pure polarized fixed point
    with pytest.raises(ValueError, match="interior mixed state"):
        build_exact_polarized_kkt_state(cell2, ModelParameters(K=0.0, J=1.0, h=(0.15, 0.1, 0.05)))

    # F5: exact translation phases distinguish M3 vs M1/M2 and 6-site vs 18-site K cells
    cls_m3, rec_m3 = classify_instability_wavevector(np.array([0.5, 0.5]))
    cls_m1, rec_m1 = classify_instability_wavevector(np.array([0.5, 0.0]))
    cls_k, rec_k = classify_instability_wavevector(np.array([1.0 / 3.0, 2.0 / 3.0]))
    assert cls_m3 == "4site_M_zigzag_stripy" and "make_honeycomb_4site_rectangular" in rec_m3
    assert cls_m1 == "4site_M_zigzag_stripy" and "make_honeycomb_supercell(2, 2)" in rec_m1
    assert "make_honeycomb_4site_rectangular (" not in rec_m1
    assert cls_k == "6site_K_120deg" and "18 sites" in rec_k and "6-site" in rec_k
