"""Unit tests for Track F3A-02: #27 F0-F2 physical projection gate and #29 A05 Zeeman absorption.

Covers:
1. Heisenberg dimer zero-weight counterexample (N=2 odd parity and N=4 2-copy even parity)
   with exact Fock/Pfaffian weight=0, Casimir=3/4 per dimer, zero gauge first moments,
   unprojected eta=-1 bound violation (-3J < -J and -6J < -2J), and zero-weight guard.
2. Exact local gauge-leakage certificate ell_j = 1/2 - 2|m_j|^2 + 2|q_j|^2 and 50% leakage
   bound across random pure and mixed Gaussian states in both kitaev_mf and conventions_v2 bases.
3. Triple-oracle physical weight equivalence (finite-Fock 2^{2N}, Pfaffian subset-sum, Thouless)
   across N=1, 2, 4, exact projected eta/C Hamiltonian equivalence, and ExactGutzwillerResult weight.
4. Exact #29 A05 Zeeman-absorption invariance under unrestricted lambdas vs explicit breakdown
   for lambda=0, scalar ansatz, and quartic exchange eta shifts.
5. Matched-parent PAV vs VAP small-cluster comparison on N=2, 4, 8 proving where unprojected
   eta=-1 branch ordering holds vs breaks and certifying E_ED <= E_VAP <= E_PAV.
"""

from __future__ import annotations

from math import sqrt

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.linalg import expm

from kitaev_mf.domain.constants import G_MATRICES, M_MATRICES, N_MATRICES
from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.qsl_bridge import conjugate_multisite_p0
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.gutzwiller_projection import (
    ZeroPhysicalWeightError,
    evaluate_exact_gutzwiller,
    torus_bonds,
)
from kitaev_mf.services.projection_oracles import (
    build_fock_majorana_operators,
    build_fock_spin_hamiltonian,
    build_heisenberg_dimer_counterexample,
    compare_matched_pav_vs_vap,
    compute_gaussian_physical_weight_pfaffian,
    compute_local_gauge_leakage,
    evaluate_fock_physical_projection,
    evaluate_gaussian_physical_weight,
    spin_lift_matrix,
    verify_zeeman_absorption_a05,
)


def _random_gaussian_covariance(
    n_sites: int,
    rng: np.random.Generator,
    *,
    pure: bool = True,
) -> NDArray[np.float64]:
    """Generate a random physical (4N, 4N) skew-symmetric Gaussian covariance matrix."""
    dim = 4 * n_sites
    raw = rng.standard_normal((dim, dim))
    q_orth, _ = np.linalg.qr(raw)
    if np.linalg.det(q_orth) < 0:
        q_orth[:, 0] *= -1.0
    sigma = np.zeros((dim, dim), dtype=np.float64)
    for k in range(2 * n_sites):
        s_k = 1.0 if pure else float(rng.uniform(0.05, 0.98))
        sigma[2 * k, 2 * k + 1] = s_k
        sigma[2 * k + 1, 2 * k] = -s_k
    om = q_orth @ sigma @ q_orth.T
    return np.asarray(0.5 * (om - om.T), dtype=np.float64)


def _exact_spin_ed_ground_energy_torus(
    nx: int,
    ny: int,
    params: ModelParameters,
) -> float:
    """Independent 2^N exact spin-ED ground energy per site on HoneycombTorus(nx, ny)."""
    n_sites = 2 * nx * ny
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
    axis_to_bt = {"x": 1, "y": 2, "z": 3}
    for u, v, ax in torus_bonds(nx, ny):
        j_mat = params.exchange_matrix(axis_to_bt[ax])
        for a in range(3):
            for b in range(3):
                if j_mat[a, b] != 0.0:
                    h_mat += float(j_mat[a, b]) * (ops[u][a] @ ops[v][b])
    h_vec = params.h_vec
    for s in range(n_sites):
        for a in range(3):
            if h_vec[a] != 0.0:
                h_mat -= float(h_vec[a]) * ops[s][a]
    evals = np.linalg.eigvalsh(0.5 * (h_mat + h_mat.conj().T))
    return float(evals[0] / float(n_sites))


def test_heisenberg_dimer_zero_weight_counterexample_n2_and_n4_even_parity() -> None:
    """Verify #27 Heisenberg dimer counterexample on N=2 (odd parity) and N=4 (even parity)."""
    j_val = 1.35

    ce2 = build_heisenberg_dimer_counterexample(j_coupling=j_val, n_copies=1)
    assert ce2.n_sites == 2
    assert ce2.max_gauge_first_moment < 1e-15
    assert np.isclose(ce2.total_casimir, 0.75, atol=1e-14)
    assert np.isclose(ce2.dimer_parity_product, -1.0, atol=1e-14)
    assert np.isclose(ce2.total_parity_expect, -1.0, atol=1e-14)
    assert abs(ce2.weight_fock) < 1e-14
    assert abs(ce2.weight_pfaffian) < 1e-14
    assert np.isclose(ce2.e_phys_min, -j_val, atol=1e-14)
    assert np.isclose(ce2.e_unproj_eta_minus1, -3.0 * j_val, atol=1e-14)
    assert ce2.e_unproj_eta_minus1 < ce2.e_phys_min
    assert np.isclose(ce2.e_unproj_eta_zero, 0.0, atol=1e-14)
    assert np.isclose(ce2.e_unproj_eta_plus1, +3.0 * j_val, atol=1e-14)
    assert ce2.zero_weight_guard_triggered is True

    # Two-copy N=4 version: even total fermion parity (+1), still w=0 and -6J < -2J!
    ce4 = build_heisenberg_dimer_counterexample(j_coupling=j_val, n_copies=2)
    assert ce4.n_sites == 4
    assert ce4.max_gauge_first_moment < 1e-15
    assert np.isclose(ce4.total_casimir, 1.5, atol=1e-14)
    assert np.isclose(ce4.dimer_parity_product, -1.0, atol=1e-14)
    assert np.isclose(ce4.total_parity_expect, +1.0, atol=1e-14)
    assert abs(ce4.weight_fock) < 1e-14
    assert abs(ce4.weight_pfaffian) < 1e-14
    assert np.isclose(ce4.e_phys_min, -2.0 * j_val, atol=1e-14)
    assert np.isclose(ce4.e_unproj_eta_minus1, -6.0 * j_val, atol=1e-14)
    assert ce4.e_unproj_eta_minus1 < ce4.e_phys_min
    assert ce4.zero_weight_guard_triggered is True


def test_random_gaussian_local_leakage_and_50_percent_bound() -> None:
    """Verify exact local leakage identity and 50% gauge-neutral bound on random Gaussian states."""
    rng = np.random.default_rng(20261202)

    for n_sites in (1, 2, 4):
        for pure in (True, False):
            for _ in range(6):
                omega = _random_gaussian_covariance(n_sites, rng, pure=pure)
                cert_kmf = compute_local_gauge_leakage(omega, basis="kitaev_mf")
                assert cert_kmf.formula_vs_pfaffian_max_err < 1e-14
                assert np.all(cert_kmf.bloch_gauge_norm_sq <= 1.0 + 1e-12)
                assert np.all(cert_kmf.site_leakage >= -1e-14)
                assert np.all(cert_kmf.site_leakage <= 1.0 + 1e-14)

                # Basis invariance under P_0 parity bridge to conventions_v2
                omega_v2 = conjugate_multisite_p0(omega)
                cert_v2 = compute_local_gauge_leakage(omega_v2, basis="conventions_v2")
                assert cert_v2.formula_vs_pfaffian_max_err < 1e-14
                assert np.allclose(cert_v2.site_leakage, cert_kmf.site_leakage, atol=1e-14)
                assert np.allclose(cert_v2.site_m, cert_kmf.site_m, atol=1e-14)
                assert np.allclose(cert_v2.site_q, cert_kmf.site_q, atol=1e-14)

    # Exact gauge-neutral (q_j = 0) 50% leakage bound: ell_j = 1/2 - 2|m_j|^2 <= 1/2
    for mag in (0.0, 0.25, 0.5, 0.85, 1.0):
        axis = rng.standard_normal(3)
        axis /= float(np.linalg.norm(axis))
        v_site = mag * (axis[0] * M_MATRICES[1] + axis[1] * M_MATRICES[2] + axis[2] * M_MATRICES[3])
        cert = compute_local_gauge_leakage(v_site, basis="kitaev_mf")
        assert cert.max_gauge_first_moment < 1e-15
        expected_ell = 0.5 * (1.0 - mag**2)
        assert np.isclose(cert.site_leakage[0], expected_ell, atol=1e-14)
        assert cert.site_leakage[0] <= 0.5 + 1e-14
        if np.isclose(mag, 1.0):
            assert abs(cert.site_leakage[0]) < 1e-14
        if np.isclose(mag, 0.0):
            assert np.isclose(cert.site_leakage[0], 0.5, atol=1e-14)


def test_triple_oracle_physical_weight_n1_n2_n4_and_zero_weight_guard() -> None:
    """Verify Fock (2^{2N}) == Pfaffian subset-sum == Thouless weights on N=1, 2, 4."""
    rng = np.random.default_rng(77123)

    for n_sites in (1, 2, 4):
        # Pure Gaussian state: triple oracle match (Fock, Pfaffian, Thouless)
        omega_pure = _random_gaussian_covariance(n_sites, rng, pure=True)
        rep_pure = evaluate_gaussian_physical_weight(omega_pure, include_fock=True)
        assert rep_pure.weight_fock is not None
        assert rep_pure.fock_vs_pfaffian_diff is not None
        assert rep_pure.fock_vs_pfaffian_diff < 1e-13
        if rep_pure.weight_thouless is not None:
            assert rep_pure.thouless_vs_pfaffian_diff is not None
            assert rep_pure.thouless_vs_pfaffian_diff < 1e-12

        # Mixed Gaussian state: Fock == Pfaffian subset-sum
        omega_mixed = _random_gaussian_covariance(n_sites, rng, pure=False)
        rep_mixed = evaluate_gaussian_physical_weight(omega_mixed, include_fock=True)
        assert rep_mixed.weight_fock is not None
        assert rep_mixed.fock_vs_pfaffian_diff is not None
        assert rep_mixed.fock_vs_pfaffian_diff < 1e-13

        # conventions_v2 basis invariance
        w_v2 = compute_gaussian_physical_weight_pfaffian(
            conjugate_multisite_p0(omega_pure), basis="conventions_v2"
        )
        assert np.isclose(w_v2, rep_pure.weight_pfaffian, atol=1e-13)

    # Zero-weight guard raises ZeroPhysicalWeightError cleanly
    q_blk = np.diag([-1.0, 1.0, 1.0, 1.0])
    omega_zero = np.block([[np.zeros((4, 4)), q_blk], [-q_blk, np.zeros((4, 4))]])
    rep_zero = evaluate_gaussian_physical_weight(omega_zero, include_fock=True)
    assert rep_zero.is_physical is False
    assert rep_zero.status == "zero_physical_weight"
    with pytest.raises(ZeroPhysicalWeightError):
        evaluate_gaussian_physical_weight(omega_zero, raise_on_zero_weight=True)

    # ExactGutzwillerResult exposes exact physical_weight on N=8 pure Kitaev (w = 2^{-(8-1)} = 1/128)
    cell = make_honeycomb_2site()
    qsl_state = MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=-0.5248645)
    gutz_res = evaluate_exact_gutzwiller(2, 2, 0.0, qsl_state, twists=((-1, -1),))
    assert np.isclose(gutz_res.physical_weight, 1.0 / 128.0, atol=1e-12)
    assert np.isclose(gutz_res.e_proj_per_site, -(1.0 + sqrt(5.0)) / 4.0, atol=1e-12)


def test_projected_hamiltonian_eta_and_general_c_equivalence() -> None:
    """Verify #27 F1: P_G H(eta, C) P_G is identical across all eta and arbitrary 3x3 C."""
    n_sites = 2
    majs = build_fock_majorana_operators(n_sites)
    dim = 1 << (2 * n_sites)
    eye_d = np.eye(dim, dtype=np.complex128)
    p_g = eye_d.copy()
    for s in range(n_sites):
        loc = majs[4 * s : 4 * s + 4]
        p_g = p_g @ (0.5 * (eye_d + loc[0] @ loc[1] @ loc[2] @ loc[3]))

    params = ModelParameters(
        J=0.23, K=-1.1, Gamma=0.37, Gamma_prime=-0.14, D=0.19, h=(0.31, -0.22, 0.45)
    )
    bonds = [(0, 1, params.exchange_matrix(3))]
    h_ref = p_g @ build_fock_spin_hamiltonian(n_sites, bonds, params.h_vec, eta=-1.0) @ p_g

    for eta in (-1.0, -0.35, 0.0, 0.42, 1.0):
        h_eta = p_g @ build_fock_spin_hamiltonian(n_sites, bonds, params.h_vec, eta=eta) @ p_g
        assert np.allclose(h_eta, h_ref, atol=1e-13)

    rng = np.random.default_rng(999)
    c_ex = rng.standard_normal((3, 3))
    c_z = rng.standard_normal((3, 3))
    h_gen = (
        p_g
        @ build_fock_spin_hamiltonian(n_sites, bonds, params.h_vec, c_exchange=c_ex, c_zeeman=c_z)
        @ p_g
    )
    assert np.allclose(h_gen, h_ref, atol=1e-13)

    # Verify spin_lift_matrix matches N_MATRICES at eta=-1 and 0.5*M_MATRICES at eta=0
    for a in (1, 2, 3):
        assert np.allclose(spin_lift_matrix(a, eta=-1.0), N_MATRICES[a], atol=1e-15)
        assert np.allclose(spin_lift_matrix(a, eta=0.0), 0.5 * M_MATRICES[a], atol=1e-15)

    # Verify local SU(2)_R gauge rotation invariance on a fixed physical parent covariance
    omega_base = _random_gaussian_covariance(n_sites, rng, pure=True)
    rep_base = evaluate_fock_physical_projection(
        omega_base,
        h_fock=build_fock_spin_hamiltonian(n_sites, bonds, params.h_vec, eta=0.0),
    )
    assert rep_base.weight_fock > 1e-6
    from kitaev_mf.domain.qsl_bridge import SO4_L

    rot = np.zeros((4 * n_sites, 4 * n_sites), dtype=np.float64)
    for s in range(n_sites):
        ang = rng.uniform(-1.0, 1.0, size=3)
        gen = ang[0] * SO4_L["x"] + ang[1] * SO4_L["y"] + ang[2] * SO4_L["z"]
        rot[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = expm(gen)
    omega_rot = rot @ omega_base @ rot.T
    rep_rot = evaluate_fock_physical_projection(
        omega_rot,
        h_fock=build_fock_spin_hamiltonian(n_sites, bonds, params.h_vec, eta=0.0),
    )
    assert np.isclose(rep_rot.weight_fock, rep_base.weight_fock, atol=1e-12)
    assert rep_rot.projected_energy is not None and rep_base.projected_energy is not None
    assert np.isclose(rep_rot.projected_energy, rep_base.projected_energy, atol=1e-12)


def test_issue29_a05_zeeman_absorption_invariance_and_failure_modes() -> None:
    """Verify #29 A05: unrestricted KKT absorbs Zeeman lift shifts; restricted/quartic fail."""
    cell = make_honeycomb_2site()
    # Non-[111] field specifically exposes failure of [111] scalar multiplier ansatz
    params = ModelParameters(K=-1.0, h=(0.15, 0.05, 0.0))
    cfg = SolverConfig(
        k_grid_shape=(8, 8),
        max_iterations=260,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        mixing_alpha=0.5,
        lambda_step=0.25,
    )

    # Standard shift: N_MATRICES (C_Z = -I) -> 0.5 * M_MATRICES (C_Z = 0)
    res_std = verify_zeeman_absorption_a05(cell, params, cfg)
    assert res_std.unrestricted_invariant is True
    assert res_std.unrestricted_energy_diff < 1e-12
    assert res_std.unrestricted_u_diff < 1e-10
    assert res_std.unrestricted_v_diff < 1e-10
    assert res_std.unrestricted_lambda_shift_err < 1e-10

    # Explicit failures when multipliers are restricted or exchange eta is changed
    assert res_std.restricted_and_quartic_break is True
    assert res_std.zero_lambda_energy_diff > 1e-2
    assert res_std.zero_lambda_state_diff > 1e-1
    assert res_std.zero_lambda_max_gauge_res > 0.5
    assert res_std.scalar_ansatz_energy_diff > 1e-3
    assert res_std.scalar_ansatz_state_diff > 5e-2
    assert res_std.quartic_eta_energy_diff > 5e-2
    assert res_std.quartic_eta_state_diff > 0.1

    # General asymmetric 3x3 C_Z matrix also absorbed exactly by lambda' = lambda - delta_C_Z^T h
    c_custom = np.array([[0.3, -0.2, 0.1], [0.4, 0.1, -0.5], [-0.2, 0.6, 0.2]], dtype=np.float64)
    res_custom = verify_zeeman_absorption_a05(cell, params, cfg, c_zeeman_alt=c_custom)
    assert res_custom.unrestricted_invariant is True
    assert res_custom.unrestricted_energy_diff < 1e-12
    assert res_custom.unrestricted_lambda_shift_err < 1e-10


def test_matched_pav_vs_vap_ordering_holds_and_breaks_n2_n4_n8() -> None:
    """Verify matched-parent PAV vs VAP on N=2, 4, 8 and where unprojected eta=-1 breaks vs holds."""
    # 1. N=2 (1x1 torus) pure Kitaev bc=(-1,-1): unprojected QSL hits -1.5 with w=0 (ordering BREAKS)
    r2 = compare_matched_pav_vs_vap(1, 1, ModelParameters(K=-1.0), bc_twist=(-1, -1))
    assert r2.n_sites == 2
    assert r2.unprojected_winner == "qsl"
    assert r2.projected_winner == "polarized"
    assert r2.unprojected_ordering_matches_projected is False
    qsl_2 = next(b for b in r2.branches if b.branch_name == "qsl")
    assert abs(qsl_2.physical_weight) < 1e-14
    assert qsl_2.is_physical is False

    # 2. N=4 (2x1 torus) pure Kitaev bc=(-1,1): zero Gutzwiller gap, ordering HOLDS
    r4 = compare_matched_pav_vs_vap(2, 1, ModelParameters(K=-1.0), bc_twist=(-1, 1), run_vap=True)
    e_ed_4 = _exact_spin_ed_ground_energy_torus(2, 1, ModelParameters(K=-1.0))
    assert r4.n_sites == 4
    assert r4.unprojected_winner == "qsl"
    assert r4.projected_winner == "qsl"
    assert r4.unprojected_ordering_matches_projected is True
    qsl_4 = next(b for b in r4.branches if b.branch_name == "qsl")
    assert qsl_4.e_proj_per_site is not None
    assert abs(qsl_4.e_unproj_per_site - qsl_4.e_proj_per_site) < 1e-12
    assert r4.e_vap_per_site is not None and r4.e_pav_best_per_site is not None
    assert e_ed_4 <= r4.e_vap_per_site + 1e-11
    assert r4.e_vap_per_site <= r4.e_pav_best_per_site + 1e-11

    # 3. N=8 (2x2 torus) pure Kitaev h=0: exact zero-flux eigenstate (zero Gutzwiller gap),
    #    strictly above global ED ground state (-sqrt(3)/2 from shorter 4-bond torus loops); ordering HOLDS
    r8_h0 = compare_matched_pav_vs_vap(
        2, 2, ModelParameters(K=-1.0), bc_twist=(-1, -1), run_vap=False
    )
    e_ed_8_h0 = _exact_spin_ed_ground_energy_torus(2, 2, ModelParameters(K=-1.0))
    assert r8_h0.unprojected_winner == "qsl"
    assert r8_h0.projected_winner == "qsl"
    assert r8_h0.unprojected_ordering_matches_projected is True
    qsl_8_h0 = next(b for b in r8_h0.branches if b.branch_name == "qsl")
    assert qsl_8_h0.e_proj_per_site is not None
    assert abs(qsl_8_h0.e_unproj_per_site - qsl_8_h0.e_proj_per_site) < 1e-12
    assert np.isclose(qsl_8_h0.e_proj_per_site, -(1.0 + sqrt(5.0)) / 4.0, atol=1e-12)
    assert e_ed_8_h0 <= qsl_8_h0.e_proj_per_site + 1e-12

    # 4. N=8 (2x2 torus) Kitaev + [111] field h=0.38: both branches converged & physical,
    #    yet unprojected eta=-1 picks polarized while exact projected PAV picks QSL (ordering BREAKS!)
    comp38 = 0.38 / sqrt(3.0)
    params_38 = ModelParameters(K=-1.0, h=(comp38, comp38, comp38))
    r8_h38 = compare_matched_pav_vs_vap(2, 2, params_38, bc_twist=(-1, -1), run_vap=False)
    assert all(b.converged and b.is_physical for b in r8_h38.branches)
    assert r8_h38.unprojected_winner == "polarized"
    assert r8_h38.projected_winner == "qsl"
    assert r8_h38.unprojected_ordering_matches_projected is False

    # 5. N=8 (2x2 torus) Kitaev + [111] field h=0.18*sqrt(3): VAP strictly lowers E_proj vs PAV
    params_vap = ModelParameters(K=-1.0, h=(0.18, 0.18, 0.18))
    r8_vap = compare_matched_pav_vs_vap(
        2, 2, params_vap, bc_twist=(-1, -1), run_vap=True, vap_maxiter=35
    )
    e_ed_8_vap = _exact_spin_ed_ground_energy_torus(2, 2, params_vap)
    assert r8_vap.e_pav_best_per_site is not None
    assert r8_vap.e_vap_per_site is not None
    assert r8_vap.vap_energy_improvement is not None
    assert e_ed_8_vap <= r8_vap.e_vap_per_site + 1e-11
    assert r8_vap.e_vap_per_site < r8_vap.e_pav_best_per_site - 1e-3
    assert r8_vap.vap_energy_improvement > 1e-3


def test_conventions_v2_parent_basis_and_unconverged_pav_regressions() -> None:
    """Verify Codex W5 F1 (conventions_v2 a_mat conversion) and F2 (unconverged branch guard)."""
    # F1a: zero-weight gauge parent in conventions_v2 gives Pfaffian = Fock = Thouless = 0
    b_gauge_v2 = conjugate_multisite_p0(G_MATRICES[1])
    rep_g = evaluate_gaussian_physical_weight(b_gauge_v2, a_mat=-b_gauge_v2, basis="conventions_v2")
    assert rep_g.weight_pfaffian == pytest.approx(0.0, abs=1e-14)
    assert rep_g.weight_fock == pytest.approx(0.0, abs=1e-14)
    assert rep_g.weight_thouless == pytest.approx(0.0, abs=1e-14)
    assert rep_g.status == "zero_physical_weight"

    # F1b: physical spin parent in conventions_v2 gives Pfaffian = Fock = Thouless = 1 (non-singular)
    b_spin_v2 = conjugate_multisite_p0(M_MATRICES[1])
    rep_m = evaluate_gaussian_physical_weight(b_spin_v2, a_mat=-b_spin_v2, basis="conventions_v2")
    assert rep_m.weight_pfaffian == pytest.approx(1.0, abs=1e-14)
    assert rep_m.weight_fock == pytest.approx(1.0, abs=1e-14)
    assert rep_m.weight_thouless == pytest.approx(1.0, abs=1e-14)
    assert rep_m.status == "physical"

    # F2: iteration exhaustion evaluates a single consistent parent and excludes unconverged branches
    h_comp = 0.18 / sqrt(3.0)
    res_exh = compare_matched_pav_vs_vap(
        2,
        2,
        ModelParameters(K=-1.0, h=(h_comp, h_comp, h_comp)),
        bc_twist=(-1, -1),
        max_iterations=1,
        run_vap=False,
    )
    qsl_b = next(b for b in res_exh.branches if b.branch_name == "qsl")
    pol_b = next(b for b in res_exh.branches if b.branch_name == "polarized")
    assert qsl_b.converged is False
    assert qsl_b.physical_weight == pytest.approx(0.0078133947760367, rel=1e-11)
    assert qsl_b.e_proj_per_site is not None and qsl_b.is_physical is True
    assert pol_b.converged is True
    assert res_exh.projected_winner == "polarized"
    assert res_exh.unprojected_winner == "polarized"
    assert res_exh.e_pav_best_per_site == pytest.approx(
        float(pol_b.e_proj_per_site or 0.0), abs=1e-13
    )
