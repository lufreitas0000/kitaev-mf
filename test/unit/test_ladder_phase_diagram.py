"""Independent unit and spin-ED oracle tests for Issue #55 ladder phase-diagram sweeps."""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import eigsh

from kitaev_mf.domain.constants import SIGMA_0, SIGMA_X, SIGMA_Y, SIGMA_Z
from kitaev_mf.services.ladder_phase_diagram import (
    ConvergenceConfig,
    SectorPointResult,
    _second_derivative_nonuniform,
    classify_ladder_phase,
    evaluate_ladder_point,
    exact_polarized_111_energy_per_site,
    exact_z_rung_dimer_energies_per_site,
    ladder_plaquette_counts,
    make_regular_2leg_ladder_cluster,
    make_vison_pair_seed,
    make_z_rung_dimer_seed,
    sorensen_phi_h_to_couplings,
    sweep_ladder_phase_diagram,
    verify_conventions_v3_unit_bridge,
)
from kitaev_mf.services.real_space_cylinder import BoundaryCondition, RealSpaceCylinderCluster

_OTHER_AXES: dict[int, tuple[int, int]] = {1: (2, 3), 2: (1, 3), 3: (1, 2)}
_PAULIS: dict[int, np.ndarray] = {1: SIGMA_X, 2: SIGMA_Y, 3: SIGMA_Z}


def _sparse_op_string(n_sites: int, ops: dict[int, np.ndarray]) -> sparse.csr_matrix:
    """Build exact 2^N Kronecker product operator on ``n_sites`` spins."""
    eye2 = sparse.csr_matrix(SIGMA_0)
    out = sparse.csr_matrix([[1.0 + 0.0j]], dtype=np.complex128)
    for site in range(n_sites):
        mat = sparse.csr_matrix(ops[site]) if site in ops else eye2
        out = sparse.kron(out, mat, format="csr")
    return out


def _build_spin12_sorensen_hamiltonian(
    cyl: RealSpaceCylinderCluster,
    phi_over_pi: float,
    h_spin12: float,
) -> sparse.csr_matrix:
    """Independent spin-1/2 (S = sigma/2) Hamiltonian directly from arXiv:2007.07259 Eqs. 1-2."""
    n_sites = cyl.num_sites
    dim = 1 << n_sites
    phi = phi_over_pi * math.pi
    k_spin = math.cos(phi)
    gamma_spin = math.sin(phi)
    s_ops = {g: 0.5 * mat for g, mat in _PAULIS.items()}

    ham = sparse.csr_matrix((dim, dim), dtype=np.complex128)
    for r in range(cyl.Lx):
        s_a = cyl.site_index(r, 0, 0)
        for d1, d2, gamma in cyl.bond_displacements:
            resolved = cyl.resolve_neighbor(r, 0, d1, d2)
            if resolved is None:
                continue
            t1, t2, _ = resolved
            s_b = cyl.site_index(t1, t2, 1)
            if k_spin != 0.0:
                ham = ham + k_spin * _sparse_op_string(
                    n_sites, {s_a: s_ops[gamma], s_b: s_ops[gamma]}
                )
            if gamma_spin != 0.0:
                a, b = _OTHER_AXES[gamma]
                ham = ham + gamma_spin * (
                    _sparse_op_string(n_sites, {s_a: s_ops[a], s_b: s_ops[b]})
                    + _sparse_op_string(n_sites, {s_a: s_ops[b], s_b: s_ops[a]})
                )

    if h_spin12 != 0.0:
        h_comp = h_spin12 / math.sqrt(3.0)
        for site in range(n_sites):
            ham = ham - h_comp * (
                _sparse_op_string(n_sites, {site: s_ops[1]})
                + _sparse_op_string(n_sites, {site: s_ops[2]})
                + _sparse_op_string(n_sites, {site: s_ops[3]})
            )
    return ham


def _build_pauli_hamiltonian_from_params(
    cyl: RealSpaceCylinderCluster,
    k_pauli: float,
    gamma_pauli: float,
    h_pauli_vec: tuple[float, float, float],
) -> sparse.csr_matrix:
    """Independent Pauli-basis Hamiltonian from ``kitaev-mf`` ``ModelParameters``."""
    n_sites = cyl.num_sites
    dim = 1 << n_sites
    ham = sparse.csr_matrix((dim, dim), dtype=np.complex128)
    for r in range(cyl.Lx):
        s_a = cyl.site_index(r, 0, 0)
        for d1, d2, gamma in cyl.bond_displacements:
            resolved = cyl.resolve_neighbor(r, 0, d1, d2)
            if resolved is None:
                continue
            t1, t2, _ = resolved
            s_b = cyl.site_index(t1, t2, 1)
            if k_pauli != 0.0:
                ham = ham + k_pauli * _sparse_op_string(
                    n_sites, {s_a: _PAULIS[gamma], s_b: _PAULIS[gamma]}
                )
            if gamma_pauli != 0.0:
                a, b = _OTHER_AXES[gamma]
                ham = ham + gamma_pauli * (
                    _sparse_op_string(n_sites, {s_a: _PAULIS[a], s_b: _PAULIS[b]})
                    + _sparse_op_string(n_sites, {s_a: _PAULIS[b], s_b: _PAULIS[a]})
                )
    for site in range(n_sites):
        for axis_idx, h_val in enumerate(h_pauli_vec, start=1):
            if h_val != 0.0:
                ham = ham - h_val * _sparse_op_string(n_sites, {site: _PAULIS[axis_idx]})
    return ham


def _exact_spin_ed_ground_state_and_wp(
    cyl: RealSpaceCylinderCluster,
    phi_over_pi: float,
    h_spin12: float,
) -> tuple[float, float]:
    """Return exact spin-ED ``(E_0 / N, mean <W_p>)`` directly in the spin-1/2 Sorensen model."""
    ham = _build_spin12_sorensen_hamiltonian(cyl, phi_over_pi, h_spin12)
    n_sites = cyl.num_sites
    if (1 << n_sites) <= 256:
        evals, evecs = np.linalg.eigh(ham.toarray())
        e0 = float(evals[0]) / float(n_sites)
        psi0 = evecs[:, 0]
    else:
        rng = np.random.default_rng(0)
        v0 = rng.standard_normal(1 << n_sites) + 1j * rng.standard_normal(1 << n_sites)
        evals_sp, evecs_sp = eigsh(ham, k=1, which="SA", tol=1e-12, v0=v0)
        e0 = float(np.real(evals_sp[0])) / float(n_sites)
        psi0 = evecs_sp[:, 0]

    wp_vals: list[float] = []
    for r, _ in cyl.active_plaquettes():
        r1 = (r + 1) % cyl.Lx
        r2 = (r + 2) % cyl.Lx
        wp_op = _sparse_op_string(
            n_sites,
            {
                cyl.site_index(r, 0, 0): SIGMA_Y,
                cyl.site_index(r1, 0, 0): SIGMA_Z,
                cyl.site_index(r2, 0, 0): SIGMA_X,
                cyl.site_index(r, 0, 1): SIGMA_X,
                cyl.site_index(r1, 0, 1): SIGMA_Z,
                cyl.site_index(r2, 0, 1): SIGMA_Y,
            },
        )
        wp_vals.append(float(np.real(np.vdot(psi0, wp_op @ psi0))))
    return (e0, float(np.mean(wp_vals)))


@pytest.mark.parametrize(
    ("phi_over_pi", "h_spin12"),
    [(-0.15, 0.25), (0.05, 0.16), (0.90, 0.30), (1.05, 0.40)],
)
def test_conventions_v3_unit_bridge_and_spin_ed_operator_equality(
    phi_over_pi: float,
    h_spin12: float,
) -> None:
    """Exact 2^8 operator equality H_spin12(phi, h) == H_Pauli(K_P, Gamma_P, h_P)."""
    couplings = sorensen_phi_h_to_couplings(phi_over_pi, h_spin12)
    bridge_err = verify_conventions_v3_unit_bridge(couplings)
    for key, val in bridge_err.items():
        assert val < 1e-15, f"Bridge check {key} failed: {val}"

    cyl = make_regular_2leg_ladder_cluster(Lx=4, bc_x="pbc")
    h_spin = _build_spin12_sorensen_hamiltonian(cyl, phi_over_pi, h_spin12)
    params = couplings.to_model_parameters()
    assert isinstance(params.K, float) and isinstance(params.Gamma, float)
    assert params.K == pytest.approx(couplings.K_pauli, abs=1e-15)
    assert params.Gamma == pytest.approx(couplings.Gamma_pauli, abs=1e-15)
    h_pauli = _build_pauli_hamiltonian_from_params(
        cyl, params.K, params.Gamma, couplings.h_pauli_vec
    )
    diff_norm = float(np.max(np.abs((h_spin - h_pauli).toarray())))
    assert diff_norm < 1e-15


def test_validation_guards_even_lx_plaquette_counts_and_bad_inputs() -> None:
    """Enforce even Lx for periodic sweeps, explicit hexagon vs square counts, and input guards."""
    with pytest.raises(ValueError, match="even Lx"):
        make_regular_2leg_ladder_cluster(Lx=5, bc_x="pbc")
    with pytest.raises(ValueError, match="even Lx"):
        make_regular_2leg_ladder_cluster(Lx=7, bc_x="apbc")
    with pytest.raises(ValueError, match="Lx >= 4"):
        make_regular_2leg_ladder_cluster(Lx=2, bc_x="pbc")

    # Odd Lx >= 5 is permitted for OBC; hexagon count (Lx - 2) stays distinct from squares (Lx - 1)
    cyl_obc = make_regular_2leg_ladder_cluster(Lx=5, bc_x="obc")
    n_hex, n_sq = ladder_plaquette_counts(5, "obc")
    assert (n_hex, n_sq) == (3, 4)
    assert len(cyl_obc.active_plaquettes()) == n_hex

    cyl_pbc = make_regular_2leg_ladder_cluster(Lx=6, bc_x="pbc")
    assert ladder_plaquette_counts(6, "pbc") == (6, 6)
    assert len(cyl_pbc.active_plaquettes()) == 6

    with pytest.raises(ValueError, match="h_spin12"):
        sorensen_phi_h_to_couplings(0.0, -0.05)
    with pytest.raises(ValueError, match="phi_over_pi"):
        sorensen_phi_h_to_couplings(float("nan"), 0.0)
    with pytest.raises(ValueError, match="tol"):
        ConvergenceConfig(tol=0.0)
    with pytest.raises(ValueError, match="temperature"):
        ConvergenceConfig(temperature=-1e-4)
    with pytest.raises(ValueError, match="Lx must be >= 2"):
        exact_polarized_111_energy_per_site(sorensen_phi_h_to_couplings(0.0, 0.1), Lx=1)
    with pytest.raises(ValueError, match="Invalid bc_x"):
        exact_polarized_111_energy_per_site(
            sorensen_phi_h_to_couplings(0.0, 0.1),
            Lx=4,
            bc_x="invalid",  # type: ignore[arg-type]
        )


def test_pure_kitaev_u6_symmetry_ed_parity_and_two_vison_pair_seed() -> None:
    """At h=0, phi=0 and phi=pi match 2^12 spin-ED (<1e-12), satisfy U6 duality, and trap 2 visons."""
    cyl = make_regular_2leg_ladder_cluster(Lx=6, bc_x="pbc")
    cfg = ConvergenceConfig(tol=1e-11)

    c_afm = sorensen_phi_h_to_couplings(0.0, 0.0)
    c_fm = sorensen_phi_h_to_couplings(1.0, 0.0)
    pt_afm, _ = evaluate_ladder_point(cyl, c_afm, config=cfg)
    pt_fm, _ = evaluate_ladder_point(cyl, c_fm, config=cfg)

    e_ed_afm, wp_ed_afm = _exact_spin_ed_ground_state_and_wp(cyl, 0.0, 0.0)
    e_ed_fm, wp_ed_fm = _exact_spin_ed_ground_state_and_wp(cyl, 1.0, 0.0)
    assert e_ed_afm == pytest.approx(e_ed_fm, abs=1e-12)
    assert wp_ed_afm == pytest.approx(1.0, abs=1e-12)
    assert wp_ed_fm == pytest.approx(1.0, abs=1e-12)

    for pt in (pt_afm, pt_fm):
        assert pt.winner_sector == "flux_free"
        assert pt.phase_tag == "qsl_flux_free"
        assert not pt.unprojected_dimer_ghost_flag
        assert pt.flux_free.converged and pt.pi_flux.converged
        assert pt.flux_free.energy_per_site == pytest.approx(e_ed_afm, abs=1e-12)
        assert pt.flux_free.double_counting_residual < 1e-12
        assert pt.flux_free.max_gauge_residual < 1e-12
        assert pt.flux_free.wp_pfaffian_mean == pytest.approx(1.0, abs=1e-12)
        assert pt.pi_flux.wp_pfaffian_mean == pytest.approx(-1.0, abs=1e-12)
        assert pt.delta_e_pi_minus_zero > 0.015

    assert pt_afm.flux_free.energy_per_site == pytest.approx(
        pt_fm.flux_free.energy_per_site, abs=1e-12
    )
    assert pt_afm.pi_flux.energy_per_site == pytest.approx(pt_fm.pi_flux.energy_per_site, abs=1e-12)

    # Localized 2-vison pair seed at h=0 is an exact excited eigenstate with 2 hexagons W_p = -1
    vp_seed = make_vison_pair_seed(cyl, c_afm.to_model_parameters())
    res_vp = cyl.solve_inhomogeneous_scmft(
        c_afm.to_model_parameters(), vp_seed, max_iter=80, tol=1e-12
    )
    assert res_vp.converged
    assert res_vp.pfaffian_plaquette_fluxes is not None
    neg_count = sum(1 for v in res_vp.pfaffian_plaquette_fluxes.values() if v < -0.5)
    pos_count = sum(1 for v in res_vp.pfaffian_plaquette_fluxes.values() if v > 0.5)
    assert (neg_count, pos_count) == (2, cyl.Lx - 2)
    assert res_vp.energy_per_site > pt_afm.flux_free.energy_per_site + 1e-3


def test_b1_longitudinal_z2_holonomy_lx4_and_lx8_ed_and_jw_parity() -> None:
    """W4 B1 regression: Lx=4k (Lx=4, 8) PBC selects seam-twisted W_leg=-1 matching ED/JW."""
    cfg = ConvergenceConfig(tol=1e-11)

    # Lx=4 PBC (N=8): exact 2^8 spin-ED ground state and retained pi_flux sector
    cyl4 = make_regular_2leg_ladder_cluster(Lx=4, bc_x="pbc")
    c0 = sorensen_phi_h_to_couplings(0.0, 0.0)
    pt4, _ = evaluate_ladder_point(cyl4, c0, config=cfg)
    e_ed4, wp_ed4 = _exact_spin_ed_ground_state_and_wp(cyl4, 0.0, 0.0)
    assert wp_ed4 == pytest.approx(1.0, abs=1e-12)
    assert pt4.winner_sector == "flux_free"
    assert pt4.phase_tag == "qsl_flux_free"
    assert pt4.flux_free.converged and pt4.flux_free.sector_retained
    assert pt4.pi_flux.converged and pt4.pi_flux.sector_retained
    assert pt4.flux_free.energy_per_site == pytest.approx(e_ed4, abs=1e-12)
    assert pt4.flux_free.wp_pfaffian_mean == pytest.approx(1.0, abs=1e-12)
    assert pt4.pi_flux.wp_pfaffian_mean == pytest.approx(-1.0, abs=1e-12)

    # Non-integrable Lx=4 PBC vs APBC exact gauge-sector equivalence
    c_ni = sorensen_phi_h_to_couplings(0.05, 0.16)
    pt4_pbc, _ = evaluate_ladder_point(cyl4, c_ni, config=ConvergenceConfig(tol=1e-9))
    cyl4_apbc = make_regular_2leg_ladder_cluster(Lx=4, bc_x="apbc")
    pt4_apbc, _ = evaluate_ladder_point(cyl4_apbc, c_ni, config=ConvergenceConfig(tol=1e-9))
    assert pt4_pbc.winner_sector == "flux_free" and pt4_apbc.winner_sector == "flux_free"
    assert pt4_pbc.flux_free.energy_per_site == pytest.approx(
        pt4_apbc.flux_free.energy_per_site, abs=1e-10
    )

    # Default Lx=8 PBC (N=16): exact 1-Majorana-per-site JW free-fermion ground energy (-0.210017694773)
    # In the flux-free seam-twisted sector (Lieb 4-cycle pi-flux u_z(r)=(-1)^r, W_leg=-1),
    # pure Kitaev matter-Majorana hopping matrix M_{ab} yields exact E_0/N = -(1/(4N)) sum |eig(i M)|.
    cyl8 = make_regular_2leg_ladder_cluster(Lx=8, bc_x="pbc")
    n8 = cyl8.num_sites
    m_mat = np.zeros((n8, n8), dtype=np.float64)
    for r in range(cyl8.Lx):
        ia = cyl8.site_index(r, 0, 0)
        ib_z = cyl8.site_index(r, 0, 1)
        uz = 1.0 if (r % 2 == 0) else -1.0
        m_mat[ia, ib_z] += 2.0 * c0.K_pauli * uz
        m_mat[ib_z, ia] -= 2.0 * c0.K_pauli * uz
        ib_x = cyl8.site_index((r + 1) % cyl8.Lx, 0, 1)
        ux = -1.0 if r == cyl8.Lx - 1 else 1.0
        m_mat[ia, ib_x] += 2.0 * c0.K_pauli * ux
        m_mat[ib_x, ia] -= 2.0 * c0.K_pauli * ux
        ib_y = cyl8.site_index((r - 1) % cyl8.Lx, 0, 1)
        uy = -1.0 if r == 0 else 1.0
        m_mat[ia, ib_y] += 2.0 * c0.K_pauli * uy
        m_mat[ib_y, ia] -= 2.0 * c0.K_pauli * uy
    e_jw8 = -0.25 * float(np.sum(np.abs(np.linalg.eigvalsh(1j * m_mat)))) / float(n8)

    pt8, _ = evaluate_ladder_point(cyl8, c0, config=cfg)
    assert pt8.winner_sector == "flux_free"
    assert pt8.flux_free.converged and pt8.flux_free.sector_retained
    assert pt8.pi_flux.converged and pt8.pi_flux.sector_retained
    assert pt8.flux_free.energy_per_site == pytest.approx(e_jw8, abs=1e-12)
    assert pt8.delta_e_pi_minus_zero == pytest.approx(0.0177440696, abs=1e-6)


def test_exact_polarized_111_product_state_oracle_and_nonuniform_second_derivative() -> None:
    """High-field FM Kitaev hits exact [111]-polarized energy, W_p = 1/27, and m_par = 1/2."""
    cyl = make_regular_2leg_ladder_cluster(Lx=8, bc_x="pbc")
    cfg = ConvergenceConfig(tol=1e-10)
    for h_s in (0.30, 0.45):
        c = sorensen_phi_h_to_couplings(1.0, h_s)
        pt, _ = evaluate_ladder_point(cyl, c, config=cfg)
        e_pol = exact_polarized_111_energy_per_site(c, Lx=8, bc_x="pbc")
        assert pt.phase_tag == "polarized_111"
        assert pt.winner.converged
        assert pt.winner_energy_per_site == pytest.approx(e_pol, abs=1e-12)
        assert pt.winner.wp_pfaffian_mean == pytest.approx(1.0 / 27.0, abs=1e-10)
        assert pt.winner.m_parallel_mean == pytest.approx(0.5, abs=1e-10)
        assert pt.winner.m_perp_mean < 1e-10
        assert pt.winner.max_gauge_residual < 1e-10

    # Nonuniform 3-point stencil reproduces exact second derivative of a quadratic polynomial
    a_coef, b_coef, c_coef = -3.25, 1.7, -0.4
    xs = (0.10, 0.25, 0.60)
    ys = tuple(a_coef * x * x + b_coef * x + c_coef for x in xs)
    d2 = _second_derivative_nonuniform(xs[0], xs[1], xs[2], ys[0], ys[1], ys[2])
    assert d2 == pytest.approx(2.0 * a_coef, abs=1e-12)


def test_unprojected_p0_duality_and_eta_minus1_ghost_dimer_detection() -> None:
    """Verify P_0^(B) unprojected symmetry at h=0 and ghost-dimer flagging against 2^12 spin-ED."""
    cyl = make_regular_2leg_ladder_cluster(Lx=6, bc_x="pbc")
    cfg = ConvergenceConfig(tol=1e-9)

    c_neg = sorensen_phi_h_to_couplings(-0.15, 0.0)
    c_pos = sorensen_phi_h_to_couplings(0.85, 0.0)
    pt_neg, _ = evaluate_ladder_point(cyl, c_neg, config=cfg)
    pt_pos, _ = evaluate_ladder_point(cyl, c_pos, config=cfg)

    e_phys_neg, e_unproj_neg = exact_z_rung_dimer_energies_per_site(c_neg)
    e_phys_pos, e_unproj_pos = exact_z_rung_dimer_energies_per_site(c_pos)
    assert e_unproj_neg == pytest.approx(e_unproj_pos, abs=1e-14)
    assert e_unproj_neg < e_phys_neg - 0.1
    assert e_unproj_pos == pytest.approx(e_phys_pos, abs=1e-14)

    # Unprojected scMFT hits the decoupled z-rung dimer bound identically at -0.15*pi and +0.85*pi
    assert pt_neg.winner.converged and pt_pos.winner.converged
    assert pt_neg.winner_energy_per_site == pytest.approx(e_unproj_neg, abs=1e-9)
    assert pt_pos.winner_energy_per_site == pytest.approx(e_unproj_pos, abs=1e-9)
    assert pt_neg.phase_tag == "decoupled_z_dimer"
    assert pt_pos.phase_tag == "decoupled_z_dimer"
    assert pt_neg.unprojected_dimer_ghost_flag is True
    assert pt_pos.unprojected_dimer_ghost_flag is False
    assert pt_neg.winner.dimer_min_weight is not None and pt_neg.winner.dimer_min_weight <= 1e-12
    assert pt_pos.winner.dimer_min_weight is not None and pt_pos.winner.dimer_min_weight >= 0.49

    # Independent 2^12 spin-ED breaks phi -> phi + pi strongly and confirms E_MF(-0.15pi) < E_ED
    e_ed_neg, _ = _exact_spin_ed_ground_state_and_wp(cyl, -0.15, 0.0)
    e_ed_pos, _ = _exact_spin_ed_ground_state_and_wp(cyl, 0.85, 0.0)
    assert pt_neg.winner_energy_per_site < e_ed_neg - 0.01  # Unprojected eta=-1 violation
    assert pt_pos.winner_energy_per_site > e_ed_pos + 0.05  # Physical variational upper bound

    # OBC phi=-0.15*pi, h=0 collapses into an x/y-leg decoupled eta=-1 ghost dimer (w = 0)
    cyl_obc = make_regular_2leg_ladder_cluster(Lx=6, bc_x="obc")
    pt_obc_neg, _ = evaluate_ladder_point(
        cyl_obc, c_neg, config=ConvergenceConfig(tol=1e-9, temperature=1e-3)
    )
    assert pt_obc_neg.winner.converged
    assert pt_obc_neg.phase_tag == "decoupled_leg_dimer"
    assert pt_obc_neg.unprojected_dimer_ghost_flag is True
    assert (
        pt_obc_neg.winner.dimer_min_weight is not None
        and pt_obc_neg.winner.dimer_min_weight <= 1e-12
    )

    # Finite-field decoupled z-rung dimer: fast convergence via make_z_rung_dimer_seed,
    # exact field-dependent 2-spin physical bound, ghost flag at -0.15*pi vs physical at +0.85*pi
    c_neg_h = sorensen_phi_h_to_couplings(-0.15, 0.10)
    pt_neg_h, _ = evaluate_ladder_point(cyl, c_neg_h, config=cfg)
    e_phys_neg_h, _ = exact_z_rung_dimer_energies_per_site(c_neg_h)
    assert pt_neg_h.winner.converged
    assert pt_neg_h.phase_tag == "decoupled_z_dimer"
    assert pt_neg_h.unprojected_dimer_ghost_flag is True
    assert pt_neg_h.winner_energy_per_site < e_phys_neg_h - 0.05
    assert pt_neg_h.winner.max_abs_leg_u < 1e-9
    assert pt_neg_h.winner.min_abs_rung_u > 0.99

    c_pos_h = sorensen_phi_h_to_couplings(0.85, 0.20)
    pt_pos_h, _ = evaluate_ladder_point(cyl, c_pos_h, config=cfg)
    e_phys_pos_h, _ = exact_z_rung_dimer_energies_per_site(c_pos_h)
    assert pt_pos_h.winner.converged
    assert pt_pos_h.phase_tag == "decoupled_z_dimer"
    assert pt_pos_h.unprojected_dimer_ghost_flag is False
    assert pt_pos_h.winner_energy_per_site > e_phys_pos_h + 1e-3
    assert pt_pos_h.winner.max_abs_leg_u < 1e-6
    assert pt_pos_h.winner.min_abs_rung_u > 0.90
    assert pt_pos_h.winner.wp_pfaffian_mean > 0.80  # Intra-rung Gamma contraction mimics W_p(Pf)
    assert abs(pt_pos_h.winner.wp_link_mean) < 1e-9  # While link-product W_p vanishes identically

    # Direct z-rung seed converges rapidly (< 30 steps) on the decoupled dimer manifold
    z_seed = make_z_rung_dimer_seed(cyl, c_pos_h.to_model_parameters())
    res_z = cyl.solve_inhomogeneous_scmft(c_pos_h.to_model_parameters(), z_seed, tol=1e-10)
    assert res_z.converged and res_z.iterations < 30


def test_classify_ladder_phase_guards_pi_flux_and_afm_product_states() -> None:
    """Uniform pi_flux with period-2 |u_b| stays pi_flux_dominant; U=0 AFM is not a z-dimer."""
    c_afm = sorensen_phi_h_to_couplings(-0.15, 0.10)
    pi_state = SectorPointResult(
        sector="pi_flux",
        seed_label="pi_flux_fresh",
        energy_per_site=-0.201,
        bdg_energy_per_site=-0.402,
        double_counting_residual=1e-12,
        wp_pfaffian_mean=-0.525,
        wp_pfaffian_std=0.0,
        wp_pfaffian_min=-0.525,
        wp_pfaffian_max=-0.525,
        wp_link_mean=-0.50,
        wp_link_std=0.0,
        m_parallel_mean=0.025,
        m_perp_mean=0.007,
        m_site_std=0.006,
        bond_u_inhomogeneity=0.12,
        min_abs_u_bond=0.69,
        max_abs_leg_u=0.95,
        min_abs_rung_u=0.80,
        max_gauge_residual=1e-11,
        bdg_gap_aux=0.10,
        converged=True,
        iterations=20,
        residual=1e-10,
        solver_stage="diis_primary",
        temperature=0.0,
        sector_retained=True,
    )
    tag_pi, ghost_pi = classify_ladder_phase(pi_state, c_afm, bc_x="pbc")
    assert tag_pi == "pi_flux_dominant"
    assert ghost_pi is False

    afm_prod = SectorPointResult(
        sector="inhomogeneous",
        seed_label="inhom_staggered",
        energy_per_site=-0.10,
        bdg_energy_per_site=-0.20,
        double_counting_residual=1e-12,
        wp_pfaffian_mean=0.0,
        wp_pfaffian_std=0.0,
        wp_pfaffian_min=0.0,
        wp_pfaffian_max=0.0,
        wp_link_mean=0.0,
        wp_link_std=0.0,
        m_parallel_mean=0.0,
        m_perp_mean=0.5,
        m_site_std=0.5,
        bond_u_inhomogeneity=0.0,
        min_abs_u_bond=0.0,
        max_abs_leg_u=0.0,
        min_abs_rung_u=0.0,
        max_gauge_residual=1e-11,
        bdg_gap_aux=0.5,
        converged=True,
        iterations=10,
        residual=1e-10,
        solver_stage="diis_primary",
        temperature=0.0,
        sector_retained=True,
    )
    tag_afm, ghost_afm = classify_ladder_phase(afm_prod, c_afm, bc_x="pbc")
    assert tag_afm == "inhomogeneous_modulated"
    assert ghost_afm is False


def test_b1_plaquette_vbs_escape_and_b2_pure_gamma_4x4_leg_coupling() -> None:
    """W4 regression: phi=+0.15*pi square VBS wins as inhomogeneous_modulated; pure Gamma != dimer."""
    cfg = ConvergenceConfig(tol=1e-9)
    b1_cases: tuple[tuple[BoundaryCondition, float], ...] = (("pbc", 0.0), ("obc", 1e-3))
    for bc_x, temp in b1_cases:
        cyl = make_regular_2leg_ladder_cluster(Lx=6, bc_x=bc_x)
        pt, _ = evaluate_ladder_point(
            cyl,
            sorensen_phi_h_to_couplings(0.15, 0.0),
            config=ConvergenceConfig(tol=1e-9, temperature=temp),
        )
        assert pt.winner.converged
        assert pt.pi_flux.sector_retained is False
        assert pt.winner_sector == "inhomogeneous"
        assert pt.phase_tag == "inhomogeneous_modulated"
        assert pt.unprojected_dimer_ghost_flag is False
        assert pt.winner.bond_u_inhomogeneity > 0.30

    # Pure Gamma (K=0, phi=0.50*pi): off-diagonal 4x4 leg coupling prevents false decoupled_z_dimer
    cyl_pbc = make_regular_2leg_ladder_cluster(Lx=6, bc_x="pbc")
    pt_g, _ = evaluate_ladder_point(cyl_pbc, sorensen_phi_h_to_couplings(0.50, 0.0), config=cfg)
    assert pt_g.winner.converged
    assert pt_g.winner.max_abs_leg_u > 0.50
    assert pt_g.phase_tag != "decoupled_z_dimer"
    assert pt_g.unprojected_dimer_ghost_flag is False


@pytest.mark.parametrize(
    ("bc_x", "temperature"),
    [("pbc", 0.0), ("apbc", 0.0), ("obc", 1e-3)],
)
def test_bc_x_comparison_pbc_apbc_obc_and_non_integrable_ed_cross_check(
    bc_x: BoundaryCondition,
    temperature: float,
) -> None:
    """All three x-BCs converge cleanly at non-integrable (phi=0.05*pi, h=0.16) with ED parity."""
    cyl = make_regular_2leg_ladder_cluster(Lx=6, bc_x=bc_x)
    couplings = sorensen_phi_h_to_couplings(0.05, 0.16)
    pt, _ = evaluate_ladder_point(
        cyl, couplings, config=ConvergenceConfig(tol=1e-9, temperature=temperature)
    )
    assert pt.flux_free.converged
    assert pt.pi_flux.converged
    assert pt.winner.converged
    assert pt.winner_sector == "flux_free"
    assert pt.phase_tag == "qsl_flux_free"
    min_flux_gap = 0.015 if bc_x != "obc" else 0.010
    assert pt.delta_e_pi_minus_zero > min_flux_gap
    assert pt.winner.double_counting_residual < 1e-9
    assert pt.winner.max_gauge_residual < 1e-8

    if bc_x == "pbc":
        e_ed, wp_ed = _exact_spin_ed_ground_state_and_wp(cyl, 0.05, 0.16)
        assert abs(pt.winner_energy_per_site - e_ed) < 5e-4
        # Full 12-Majorana Pfaffian W_p tracks exact spin-ED <W_p> far closer than factorized link
        assert abs(pt.winner.wp_pfaffian_mean - wp_ed) < abs(pt.winner.wp_link_mean - wp_ed)


def test_mini_afm_and_fm_sweep_and_acid_export_roundtrip(tmp_path: Path) -> None:
    """Verify 2D sweep runner, susceptibilities, convergence summary, and ACID .dat/.meta.json."""
    scripts_w3 = Path(__file__).resolve().parents[2] / "scripts" / "wave3"
    if str(scripts_w3) not in sys.path:
        sys.path.insert(0, str(scripts_w3))
    import run_ladder_phase_diagram as cli_mod

    sweep = sweep_ladder_phase_diagram(
        window_name="afm",
        phi_over_pi_grid=(-0.05, 0.0, 0.05),
        h_spin12_grid=(0.0, 0.10, 0.20),
        Lx=6,
        bc_x="pbc",
        config=ConvergenceConfig(tol=1e-9),
    )
    summary = sweep.convergence_summary()
    assert summary["total_points"] == 9
    assert summary["sector_converged"]["flux_free"] == 9
    assert summary["sector_converged"]["pi_flux"] == 9
    assert summary["sector_converged"]["inhomogeneous"] == 9
    assert summary["max_double_counting_err"] < 1e-9
    assert sweep.chi_h_grid[(1, 0)] is None
    assert sweep.chi_h_grid[(1, 2)] is None
    assert sweep.chi_h_grid[(1, 1)] is not None and sweep.chi_h_grid[(1, 1)] > 0.0
    assert sweep.chi_phi_grid[(0, 1)] is None
    assert sweep.chi_phi_grid[(1, 1)] is not None

    dat_path, meta_path = cli_mod.export_sweep_acid(sweep, tmp_path)
    assert dat_path.is_file() and meta_path.is_file()
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    assert meta["conventions_version"] == "conventions-v3.0"
    assert meta["n_rows"] == 9
    assert meta["parameters"]["handoff_target"] == "lufreitas0000/kitaev-vison-dynamics#2"
    assert meta["parameters"]["downstream_hypotheses"] == ["HC-KVD-01", "HC-KVD-02"]
    guidance = meta["parameters"]["consumer_guidance"]
    assert "ret_ff==1 & ret_pi==1" in guidance["delta_e_pi_minus_0"]
    assert "phase_tag" in guidance["phase_classification"]
    assert "auxiliary_bdg_quasiparticle_only" in guidance["bdg_gap_aux"]
    assert "phi=+0.85*pi" in guidance["ghost_and_dimer_caveats"]
    assert meta["parameters"]["n_eq30_hexagons"] == 6
    assert meta["parameters"]["n_four_site_squares"] == 6
    assert meta["sha256"] == hashlib.sha256(dat_path.read_bytes()).hexdigest()

    data_lines = [
        ln
        for ln in dat_path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#")
    ]
    assert len(data_lines) == 10  # 1 column header + 9 data rows
    assert len(data_lines[0].split()) == len(cli_mod.SWEEP_COLUMNS)
    for row in data_lines[1:]:
        assert len(row.split()) == len(cli_mod.SWEEP_COLUMNS)

    with pytest.raises(SystemExit):
        cli_mod.main(["--window", "both", "--phi-grid", "0.0,0.05"])


def test_committed_issue55_kvd2_acid_handoff_datasets() -> None:
    """Verify committed Issue #55 Lx=8 PBC AFM/FM ACID handoff tables and NW-1 filtering."""
    wave3_dir = Path(__file__).resolve().parents[2] / "data" / "processed" / "benchmarks" / "wave3"
    expected = [
        ("issue55_ladder_2007_07259_afm_lx8_pbc", 130, 3),
        ("issue55_ladder_2007_07259_fm_lx8_pbc", 90, 0),
    ]
    for stem, n_rows, expected_ghosts in expected:
        dat_path = wave3_dir / f"{stem}.dat"
        meta_path = wave3_dir / f"{stem}.meta.json"
        assert dat_path.is_file(), f"Missing ACID benchmark: {dat_path}"
        assert meta_path.is_file(), f"Missing ACID sidecar: {meta_path}"
        assert dat_path.stat().st_size < 100_000, f"{dat_path.name} exceeds 100 KB L1 cap"

        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        assert meta["schema_version"] == 2
        assert meta["conventions_version"] == "conventions-v3.0"
        assert meta["source_repo"] == "kitaev-mf"
        assert meta["git_dirty"] is False
        assert len(meta["git_sha"]) == 40
        assert meta["n_rows"] == n_rows
        assert meta["sha256"] == hashlib.sha256(dat_path.read_bytes()).hexdigest()

        params = meta["parameters"]
        assert params["handoff_target"] == "lufreitas0000/kitaev-vison-dynamics#2"
        assert params["downstream_hypotheses"] == ["HC-KVD-01", "HC-KVD-02"]
        guidance = params["consumer_guidance"]
        assert "ret_ff==1 & ret_pi==1" in guidance["delta_e_pi_minus_0"]
        assert "phase_tag" in guidance["phase_classification"]
        assert "auxiliary_bdg_quasiparticle_only" in guidance["bdg_gap_aux"]

        conv = params["convergence_summary"]
        assert conv["winner_converged"] == n_rows
        assert conv["sector_converged"] == {
            "flux_free": n_rows,
            "pi_flux": n_rows,
            "inhomogeneous": n_rows,
        }
        assert conv["max_double_counting_err"] < 1e-9
        assert conv["max_gauge_residual"] < 1e-9
        assert conv["unprojected_dimer_ghost_points"] == expected_ghosts

        lines = [
            ln
            for ln in dat_path.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.startswith("#")
        ]
        cols = lines[0].split()
        rows = [ln.split() for ln in lines[1:]]
        assert len(rows) == n_rows
        idx = {name: i for i, name in enumerate(cols)}
        retained = [
            r
            for r in rows
            if r[idx["conv_ff"]] == "1"
            and r[idx["conv_pi"]] == "1"
            and r[idx["ret_ff"]] == "1"
            and r[idx["ret_pi"]] == "1"
        ]
        assert len(retained) > 0
        assert all(float(r[idx["delta_e_pi_minus_0"]]) > 0.0 for r in retained)
        ghosts = [r for r in rows if r[idx["ghost_dimer_flag"]] == "1"]
        assert len(ghosts) == expected_ghosts
