"""Unit tests for Track F4-02 (`kitaev-mf#12`): Pedrocchi parity, Feshbach contracts & ED oracles."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from kitaev_mf.services.external_chi_anchors import load_kitaev_numerics_chi_anchors
from test.oracles.exact_pt_contracts import (
    ResolventPoleError,
    adjacent_vison_pair_displacements,
    build_links_for_flux_mask,
    build_torus_links,
    compute_torus_plaquette_fluxes_u,
    compute_torus_wilson_loops_u,
    enumerate_exhaustive_torus_flux_sectors,
    evaluate_compressed_feshbach_contract,
    evaluate_four_twist_sectors,
    evaluate_torus_parity_sector,
    evaluate_vison_pair_separation_table,
    is_occupation_vector_physical,
    pedrocchi_sigma_geom,
    verify_clifford_sigma_geom,
    verify_wave2_gutzwiller_parity_bridge,
)
from test.oracles.exact_pt_spin_oracles import (
    build_joint_flux_free_projector,
    build_standard_spin_zeeman_operator,
    build_torus_spin_hamiltonian_and_plaquettes,
    compute_exact_spin_ed_susceptibility_oracle,
)


def test_pedrocchi_sigma_geom_matches_exact_clifford_inversions() -> None:
    """Verify `sigma_geom = (-1)^(L1*L2 + L1 + L2)` directly against 8N Majorana inversions.

    Specifically catches the legacy `t12` sign defect `(-1)^(L1 + L2)` on odd x odd tori (3x3).
    """
    for nx, ny in [(2, 2), (2, 3), (3, 2), (3, 3), (2, 4), (3, 4), (4, 4)]:
        assert pedrocchi_sigma_geom(nx, ny) == verify_clifford_sigma_geom(nx, ny)
    assert pedrocchi_sigma_geom(3, 3) == -1
    assert (-1) ** (3 + 3) != pedrocchi_sigma_geom(3, 3)


def test_torus_link_plaquette_and_wilson_identities() -> None:
    """Verify exact finite-graph flux product, single-flip incidence, and seam twists."""
    for nx, ny in [(2, 2), (2, 3), (3, 3)]:
        u0 = build_torus_links(nx, ny, bc_twist=(1, 1))
        w0 = compute_torus_plaquette_fluxes_u(u0)
        assert np.all(w0 == 1)
        assert compute_torus_wilson_loops_u(u0) == (1, 1)

        # Seam twists preserve all plaquettes and flip corresponding noncontractible Wilson loops
        for bc in [(1, -1), (-1, 1), (-1, -1)]:
            u_tw = build_torus_links(nx, ny, bc_twist=bc)
            assert np.all(compute_torus_plaquette_fluxes_u(u_tw) == 1)
            assert compute_torus_wilson_loops_u(u_tw) == bc

        # Flipping one bond flips exactly two adjacent plaquettes and preserves prod W_p = +1
        for ax in ("x", "y", "z"):
            u_fl = build_torus_links(nx, ny, flipped_bonds=((0, 0, ax),))
            w_fl = compute_torus_plaquette_fluxes_u(u_fl)
            assert int(np.sum(w_fl == -1)) == 2
            assert int(np.prod(w_fl)) == 1

        # Odd vison count is topologically forbidden on a periodic torus
        with pytest.raises(ValueError, match="odd vison"):
            build_links_for_flux_mask(1, nx, ny)


def test_zero_mode_state_versus_energy_physicality_contract() -> None:
    """Enforce `W001-FND-03`: zero-mode sectors admit 2^(n_0 - 1) physical states, not all vectors."""
    # On 3x3 zero-flux bc=(1, 1), Dirac points give n_zero_modes = 2 => 2^(2-1) = 2 physical GS
    u33 = build_torus_links(3, 3, bc_twist=(1, 1))
    sec33 = evaluate_torus_parity_sector(3, 3, u33, (1, 1))
    assert sec33.n_zero_modes == 2
    assert sec33.vacuum_is_physical is None
    assert sec33.gs_degeneracy == 2
    assert np.isclose(sec33.e_phys, sec33.e_vac, atol=1e-12)

    # Exactly half of occupation vectors in the 2-mode zero subspace are physical, NOT all of them!
    zero_occ_vectors = [
        [0, 0] + [0] * 7,
        [1, 0] + [0] * 7,
        [0, 1] + [0] * 7,
        [1, 1] + [0] * 7,
    ]
    phys_flags = [is_occupation_vector_physical(occ, sec33) for occ in zero_occ_vectors]
    assert sum(phys_flags) == 2
    assert not all(phys_flags)


def test_exhaustive_small_torus_spectra_match_kitaev_numerics_anchors() -> None:
    """Cross-check exhaustive Pedrocchi parity flux spectra on N=8, 12, 18 against `kitaev-numerics#31`."""
    expected_map = {a.n_sites: a for a in load_kitaev_numerics_chi_anchors()}

    # N=8 (2x2): global GS is 4-vison (pi-flux), Delta_flux < 0; all nonzero pairs are adjacent
    s22 = enumerate_exhaustive_torus_flux_sectors(2, 2)
    a8 = expected_map[8]
    assert s22.g0_global == a8.g0 == 1
    assert np.isclose(s22.e0_per_site, a8.energy_per_site, atol=1e-11)
    assert np.isclose(s22.first_gap, a8.first_gap, atol=1e-9)
    assert s22.gs_vison_counts == (4,)
    assert s22.delta_flux < -0.45  # pi-flux lies below P_ff!
    assert s22.separated_pair_min_gap is None

    # N=12 (2x3) and (3x2): global GS is 4-fold, Delta_flux == 0, minimum adjacent gap agrees (0.5053)
    s23 = enumerate_exhaustive_torus_flux_sectors(2, 3)
    s32 = enumerate_exhaustive_torus_flux_sectors(3, 2)
    a12 = expected_map[12]
    assert s23.g0_global == a12.g0 == 4
    assert np.isclose(s23.e0_per_site, a12.energy_per_site, atol=1e-11)
    assert np.isclose(s23.first_gap, a12.first_gap, atol=1e-9)
    assert s23.gs_vison_counts == (0, 4)
    assert np.isclose(s23.delta_flux, 0.0, atol=1e-12)
    assert s23.separated_pair_min_gap is None
    assert s32.separated_pair_min_gap is None
    assert np.isclose(s32.adjacent_pair_gap, s23.adjacent_pair_gap, atol=1e-12)
    assert np.isclose(s32.adjacent_pair_gap, 0.505328687332, atol=1e-10)

    # N=18 (3x3): first torus where P_ff is strictly global GS (g0=3), separated pair < adjacent pair
    s33 = enumerate_exhaustive_torus_flux_sectors(3, 3)
    a18 = expected_map[18]
    assert s33.g0_global == a18.g0 == 3
    assert np.isclose(s33.e0_per_site, a18.energy_per_site, atol=1e-11)
    assert np.isclose(s33.first_gap, a18.first_gap, atol=1e-9)
    assert s33.gs_vison_counts == (0,)
    assert s33.q_min_vison_count == 2
    assert np.isclose(s33.delta_flux, a18.first_gap, atol=1e-9)
    assert s33.separated_pair_min_gap is not None
    assert s33.separated_pair_min_gap < s33.adjacent_pair_gap  # 0.2169 << 0.5731 (`W001-FND-03`)

    # Verify index-for-index coordinate match with spin `torus_plaquettes` on 3x3 (e.g. z-bond flip -> [0, 5])
    from kitaev_mf.services.gutzwiller_projection import torus_plaquettes

    u_z00 = build_torus_links(3, 3, flipped_bonds=((0, 0, "z"),))
    w_u = compute_torus_plaquette_fluxes_u(u_z00).ravel()
    assert list(np.flatnonzero(w_u == -1)) == [0, 5]
    spin_plaqs = torus_plaquettes(3, 3)
    assert [i for i, fac in enumerate(spin_plaqs) if (0, "x") in fac or (0, "y") in fac] == [0, 5]
    assert len(adjacent_vison_pair_displacements(3, 3)) == 6

    # M0.4/M0.5: separated vison pairs on 4x4 show finite-size pair variation
    pair44 = evaluate_vison_pair_separation_table(4, 4)
    assert pair44[(0, 1)] > 0.0
    assert min(pair44.values()) > 0.0


def test_wave2_gutzwiller_parity_bridge_agrees_across_flux_sectors() -> None:
    """Connect Wave-2 Gutzwiller Thouless projection directly to Pedrocchi 0-QP / 1-QP sectors."""
    cases = [
        (2, 2, "zero_flux", (-1, -1), False),
        (2, 2, "pi_flux", (1, -1), False),
        (2, 3, "zero_flux", (-1, -1), False),
        (2, 3, "two_vison", (1, 1), False),
        (2, 3, "pi_flux", (1, 1), True),  # Pedrocchi odd-parity obstruction -> 1-QP repair!
    ]
    for nx, ny, sector, bc, expect_1qp in cases:
        res = verify_wave2_gutzwiller_parity_bridge(nx, ny, sector, bc)  # type: ignore[arg-type]
        assert res.pedrocchi_requires_1qp is expect_1qp
        assert res.gutzwiller_used_1qp is expect_1qp
        assert res.energy_diff < 1e-12
        if sector == "zero_flux":
            assert np.isclose(res.gutzwiller_plaquette_flux, 1.0, atol=1e-12)
        elif sector == "pi_flux":
            assert np.isclose(res.gutzwiller_plaquette_flux, -1.0, atol=1e-12)


def test_w001_fnd_02_03_05_feshbach_and_zeeman_repairs() -> None:
    """Regression witnesses for `W001-FND-02`, `W001-FND-03`, and `W001-FND-05`."""
    # W001-FND-05: 1-spin Y Zeeman equals -sigma_y (NOT +sigma_y)
    sigma_y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    vy = build_standard_spin_zeeman_operator(1, (0.0, 1.0, 0.0))
    assert np.allclose(vy, -sigma_y, atol=0.0)
    assert not np.allclose(vy, +sigma_y, atol=1e-6)

    # W001-FND-03 witness 1: energy-shift covariance (genuine zero eigenvalues preserved!)
    h_base = np.diag([-3.0, -1.0])
    p_proj = np.diag([1.0, 0.0])
    r0 = evaluate_compressed_feshbach_contract(h_base, p_proj, external_energy=-3.0)
    r_shift = evaluate_compressed_feshbach_contract(
        h_base + 3.0 * np.eye(2), p_proj, external_energy=0.0
    )
    assert np.isclose(r0.delta_flux, 2.0, atol=1e-14)
    assert np.isclose(r_shift.e_p_min, 0.0, atol=1e-14)
    assert np.isclose(r_shift.delta_flux, 2.0, atol=1e-14)
    assert np.isclose(r_shift.resolvent_norm, 0.5, atol=1e-14)

    # W001-FND-03 witness 2: joint projector vs single-W projector
    h4 = np.diag([-4.0, -3.0, -2.0, -1.0])
    w1 = np.diag([1.0, 1.0, -1.0, -1.0])
    w2 = np.diag([1.0, -1.0, 1.0, -1.0])
    p_joint = build_joint_flux_free_projector([w1, w2])
    r_joint = evaluate_compressed_feshbach_contract(h4, p_joint, external_energy=-4.0)
    assert r_joint.rank_p == 1 and r_joint.rank_q == 3
    assert np.isclose(r_joint.delta_flux, 1.0, atol=1e-14)

    # W001-FND-03 witness 3: fixed (P, Q) labels never swap when E_Q_min < E_P_min
    p_upper = np.diag([0.0, 1.0])
    r_fixed = evaluate_compressed_feshbach_contract(h_base, p_upper, external_energy=-1.0)
    assert np.isclose(r_fixed.e_p_min, -1.0, atol=1e-14)
    assert np.isclose(r_fixed.e_q_min, -3.0, atol=1e-14)
    assert np.isclose(r_fixed.delta_flux, -2.0, atol=1e-14)
    assert r_fixed.in_resolvent_set and not r_fixed.strictly_below_q
    with pytest.raises(ResolventPoleError, match="not strictly below|>= E_Q_min"):
        evaluate_compressed_feshbach_contract(
            h_base, p_upper, external_energy=-1.0, require_below_q=True
        )

    # Resolvent pole crossing cleanly raises ResolventPoleError
    with pytest.raises(ResolventPoleError, match="collides"):
        evaluate_compressed_feshbach_contract(h_base, p_proj, external_energy=-1.0)

    # F3: NaN/inf external energy, negative pole_tol, and non-finite inputs fail closed
    with pytest.raises(ValueError, match="external_energy"):
        evaluate_compressed_feshbach_contract(h_base, p_proj, external_energy=float("nan"))
    with pytest.raises(ValueError, match="pole_tol"):
        evaluate_compressed_feshbach_contract(h_base, p_proj, external_energy=-1.0, pole_tol=-1e-3)

    # W001-FND-02 witness: PVP = 0 does NOT force H_eff^(2) = 0; H_eff^(2) <= 0 strictly!
    v_2x2 = np.array([[0.0, 0.2], [0.2, 0.0]], dtype=np.complex128)
    r_2x2 = evaluate_compressed_feshbach_contract(
        np.diag([0.0, 2.0]), p_proj, external_energy=0.0, v_pert=v_2x2, require_below_q=True
    )
    assert r_2x2.h_eff_1 is not None and r_2x2.h_eff_2 is not None
    assert float(np.max(np.abs(r_2x2.h_eff_1))) == 0.0
    assert np.isclose(r_2x2.h_eff_2[0, 0].real, -0.02, atol=1e-14)
    assert r_2x2.h_eff_2_max_eig is not None and r_2x2.h_eff_2_max_eig <= 0.0
    assert r_2x2.neumann_certified is True

    # Rank-two below-Q witness: eigenvalues [-0.02, 0] (negative semidefinite, nonzero kernel on ker(QVP))
    h_r3 = np.diag([0.0, 0.0, 2.0])
    p_r2 = np.diag([1.0, 1.0, 0.0])
    v_r3 = np.array([[0.0, 0.0, 0.2], [0.0, 0.0, 0.0], [0.2, 0.0, 0.0]], dtype=np.complex128)
    r_semi = evaluate_compressed_feshbach_contract(
        h_r3, p_r2, external_energy=0.0, v_pert=v_r3, require_below_q=True
    )
    assert r_semi.h_eff_2 is not None
    assert np.allclose(np.linalg.eigvalsh(r_semi.h_eff_2), np.array([-0.02, 0.0]), atol=1e-14)

    # Full 2x2 torus (N=8): verify joint P_ff/Q_flux resolvent & in-gap behavior
    h_22, plaqs_22 = build_torus_spin_hamiltonian_and_plaquettes(2, 2, K=1.0)
    p_ff_22 = build_joint_flux_free_projector(plaqs_22)
    e_p_min_22 = min(r.e_phys for r in evaluate_four_twist_sectors(2, 2))
    rep_22 = evaluate_compressed_feshbach_contract(
        h_22,
        p_ff_22,
        external_energy=e_p_min_22,
        v_pert=build_standard_spin_zeeman_operator(8, (0.01, 0.01, 0.01)),
    )
    assert rep_22.rank_p == 32 and rep_22.rank_q == 224
    assert np.isclose(rep_22.e_p_min, e_p_min_22, atol=1e-12)
    assert np.isclose(rep_22.e_q_min, -4.0 * np.sqrt(3.0), atol=1e-12)
    assert rep_22.delta_flux < 0.0
    assert rep_22.in_resolvent_set and not rep_22.strictly_below_q
    assert rep_22.h_eff_1 is not None and float(np.max(np.abs(rep_22.h_eff_1))) < 1e-13
    assert rep_22.h_eff_2_norm is not None and rep_22.h_eff_2_norm > 1e-4


def test_spin_ed_susceptibility_oracles_match_kitaev_numerics_export() -> None:
    """Verify exact finite-torus spin-ED susceptibility on N=8 and N=12 against `kitaev-numerics#31`."""
    sibling_dat = Path(
        "/home/lu/Projects/research/qsl/kitaev-numerics/.worktrees/feat-f4-zero-field-chi/"
        "data/exports/zero_field_susceptibility_n8_n12_n18.dat"
    )
    chi_input = sibling_dat if sibling_dat.is_file() else None
    anchors = {a.n_sites: a for a in load_kitaev_numerics_chi_anchors(chi_input)}
    assert set(anchors.keys()) == {8, 12, 18}

    # N=8 (2x2): exact dense ED matches 2.154700538379 = 1 + 2/sqrt(3)
    ed8 = compute_exact_spin_ed_susceptibility_oracle(2, 2)
    a8 = anchors[8]
    assert ed8.g0 == a8.g0 == 1
    assert np.isclose(ed8.e0_per_site, a8.energy_per_site, atol=1e-11)
    assert np.isclose(ed8.chi_iso_111, a8.chi_iso_111, atol=1e-11)
    assert np.isclose(ed8.chi_adiab_111, a8.chi_adiab_111, atol=1e-11)
    assert np.isclose(ed8.chi_iso_111, 1.0 + 2.0 / np.sqrt(3.0), atol=1e-12)
    assert ed8.pvp_norm < 1e-13 and ed8.max_cg_residual < 1e-12

    # N=12 (2x3): exact sparse real-split CG matches chi_iso=2.885769132372, chi_adiab=3.457647640264
    ed12 = compute_exact_spin_ed_susceptibility_oracle(2, 3)
    a12 = anchors[12]
    assert ed12.g0 == a12.g0 == 4
    assert np.isclose(ed12.e0_per_site, a12.energy_per_site, atol=1e-11)
    assert np.isclose(ed12.chi_iso_111, a12.chi_iso_111, atol=1e-10)
    assert np.isclose(ed12.chi_adiab_111, a12.chi_adiab_111, atol=1e-10)
    assert np.isclose(float(np.min(ed12.w111_eigs)), a12.w111_min_eig, atol=1e-9)
    assert np.isclose(float(np.max(ed12.w111_eigs)), a12.w111_max_eig, atol=1e-9)
    assert ed12.pvp_norm < 1e-12 and ed12.max_cg_residual < 1e-11
