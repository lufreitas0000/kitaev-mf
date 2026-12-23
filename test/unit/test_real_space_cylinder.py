"""Unit tests for generalized Lx x Ly honeycomb ladder/cylinder 4-Majorana scMFT."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import eigsh

from kitaev_mf.domain.constants import SIGMA_0, SIGMA_X, SIGMA_Y, SIGMA_Z
from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import InhomogeneousMeanFieldState, MeanFieldState
from kitaev_mf.services import real_space_cylinder as rsc_mod
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.fixed_point import JointAndersonSolver
from kitaev_mf.services.real_space import RealSpaceTorusCluster
from kitaev_mf.services.real_space_cylinder import (
    BoundaryCondition,
    FluxSector,
    RealSpaceCylinderCluster,
)
from kitaev_mf.services.vortex_pair_scaling import compute_inhomogeneous_gaussian_energy


def _independent_jw_matter_energy_per_site(
    cyl: RealSpaceCylinderCluster,
    k_val: float,
    sector: FluxSector = "flux_free",
) -> float:
    """Independent 1-Majorana-per-site Jordan-Wigner / Kitaev matter Hamiltonian oracle.

    Builds H_matter = (i/4) c^T M c directly from nearest-neighbor bonds with M_{A,B} = -2 K u_b
    (multiplied by the fermion boundary twist bc_sign) without touching SO(4) Majorana tensors.
    """
    n_sites = cyl.num_sites
    m_mat = np.zeros((n_sites, n_sites), dtype=np.float64)
    displacements = cyl.bond_displacements
    for m2 in range(cyl.Ly):
        for m1 in range(cyl.Lx):
            s_a = cyl.site_index(m1, m2, 0)
            for b_idx, (d1, d2, _gamma) in enumerate(displacements):
                resolved = cyl.resolve_neighbor(m1, m2, d1, d2)
                if resolved is None:
                    continue
                t1, t2, bc_sign = resolved
                s_b = cyl.site_index(t1, t2, 1)
                if cyl.geometry == "regular_2leg_ladder":
                    u_sign = -1.0 if (b_idx == 0 and m1 % 2 == 1) else 1.0
                    if sector == "pi_flux" and b_idx == 1 and m1 % 2 == 1:
                        u_sign *= -1.0
                else:
                    u_sign = -1.0 if (sector == "pi_flux" and b_idx == 0 and m1 % 2 == 1) else 1.0
                val = -2.0 * k_val * u_sign * bc_sign
                m_mat[s_a, s_b] += val
                m_mat[s_b, s_a] -= val
    eigvals = np.linalg.eigvalsh(1j * m_mat.astype(np.complex128))
    return -0.5 * float(np.sum(eigvals[eigvals > 1e-12])) / float(n_sites)


def _sparse_pauli_string(n_sites: int, ops: dict[int, np.ndarray]) -> sparse.csr_matrix:
    """Build sparse 2^N Kronecker product for local Pauli operators at specified sites."""
    eye2 = sparse.csr_matrix(SIGMA_0)
    out = sparse.csr_matrix([[1.0 + 0.0j]], dtype=np.complex128)
    for site in range(n_sites):
        mat = sparse.csr_matrix(ops[site]) if site in ops else eye2
        out = sparse.kron(out, mat, format="csr")
    return out


def _independent_exact_spin_ed_energy_per_site(
    cyl: RealSpaceCylinderCluster,
    k_val: float,
) -> float:
    """Independent exact 2^N many-body Pauli spin ED ground-state energy oracle."""
    n_sites = cyl.num_sites
    paulis = {1: SIGMA_X, 2: SIGMA_Y, 3: SIGMA_Z}
    dim = 1 << n_sites
    h_spin = sparse.csr_matrix((dim, dim), dtype=np.complex128)
    for m2 in range(cyl.Ly):
        for m1 in range(cyl.Lx):
            s_a = cyl.site_index(m1, m2, 0)
            for d1, d2, gamma in cyl.bond_displacements:
                resolved = cyl.resolve_neighbor(m1, m2, d1, d2)
                if resolved is None:
                    continue
                t1, t2, _ = resolved
                s_b = cyl.site_index(t1, t2, 1)
                h_spin = h_spin + k_val * _sparse_pauli_string(
                    n_sites, {s_a: paulis[gamma], s_b: paulis[gamma]}
                )
    if dim <= 256:
        eigvals = np.linalg.eigvalsh(h_spin.toarray())
        return float(eigvals[0]) / float(n_sites)
    eigvals_sp = eigsh(h_spin, k=1, which="SA", tol=1e-14, return_eigenvectors=False)
    return float(np.real(eigvals_sp[0])) / float(n_sites)


def test_pbc_pbc_square_cylinder_matches_torus_exactly() -> None:
    """RealSpaceCylinderCluster(L, L, pbc, pbc) must match RealSpaceTorusCluster(L) identically."""
    L = 4
    params = ModelParameters(K=-1.0, Gamma=0.15, h=(0.05, 0.05, 0.05))
    torus = RealSpaceTorusCluster(L=L)
    cyl = RealSpaceCylinderCluster(Lx=L, Ly=L, bc_x="pbc", bc_y="pbc")

    seed = cyl.make_flux_sector_seed(sector="flux_free", params=params)
    A_torus = torus.assemble_skew_hamiltonian(params, seed)
    A_cyl = cyl.assemble_skew_hamiltonian(params, seed)
    np.testing.assert_allclose(A_cyl, A_torus, atol=1e-14)

    omega_t, e_t = torus.solve_covariance_complex_eigh(A_torus)
    omega_c, e_c = cyl.solve_covariance(A_cyl)
    assert e_c == pytest.approx(e_t, abs=1e-13)
    np.testing.assert_allclose(omega_c, omega_t, atol=1e-12)

    flux_t = torus.compute_plaquette_fluxes(omega_t)
    flux_c = cyl.compute_plaquette_fluxes(omega_c)
    assert set(flux_c.keys()) == set(flux_t.keys())
    for p in flux_t:
        assert flux_c[p] == pytest.approx(flux_t[p], abs=1e-12)

    state_c = cyl.extract_inhomogeneous_state(omega_c)
    e_cyl_wick = cyl.compute_gaussian_energy(state_c, params)
    e_tor_wick = compute_inhomogeneous_gaussian_energy(state_c, L, params)
    assert e_cyl_wick.E_total == pytest.approx(e_tor_wick.E_total, abs=1e-13)
    assert e_cyl_wick.per_site == pytest.approx(e_tor_wick.per_site, abs=1e-13)


@pytest.mark.parametrize("Ly", [2, 3, 4])
@pytest.mark.parametrize("bc_x", ["pbc", "apbc", "obc"])
@pytest.mark.parametrize("bc_y", ["obc", "pbc", "apbc"])
def test_plaquette_counts_and_flux_sectors_across_ly(
    Ly: int, bc_x: BoundaryCondition, bc_y: BoundaryCondition
) -> None:
    """Verify exact plaquette counts, W_p=+1 invariance under APBC_x/APBC_y, and W_p=-1 pi-flux."""
    Lx = 6
    cyl = RealSpaceCylinderCluster(Lx=Lx, Ly=Ly, bc_x=bc_x, bc_y=bc_y)
    expected_plaquettes = (Lx - 1 if bc_x == "obc" else Lx) * (Ly - 1 if bc_y == "obc" else Ly)
    assert len(cyl.active_plaquettes()) == expected_plaquettes

    params_k = ModelParameters(K=-1.0)

    # Flux-free sector: W_p == +1 on every active hexagon under all PBC/APBC/OBC combinations
    seed_0 = cyl.make_flux_sector_seed(sector="flux_free", params=params_k)
    A0 = cyl.assemble_skew_hamiltonian(params_k, seed_0)
    omega0, e0 = cyl.solve_covariance(A0)
    flux0 = cyl.compute_plaquette_fluxes(omega0)
    for p, wp in flux0.items():
        assert wp == pytest.approx(1.0, abs=1e-12)
        assert cyl.compute_plaquette_pfaffian_flux(omega0, p) == pytest.approx(1.0, abs=1e-12)

    # Pi-flux sector: W_p == -1 on every active hexagon and strictly higher energy (Lieb's theorem)
    seed_pi = cyl.make_flux_sector_seed(sector="pi_flux", params=params_k)
    Api = cyl.assemble_skew_hamiltonian(params_k, seed_pi)
    omegapi, epi = cyl.solve_covariance(Api)
    fluxpi = cyl.compute_plaquette_fluxes(omegapi)
    for p, wp in fluxpi.items():
        assert wp == pytest.approx(-1.0, abs=1e-12)
        assert cyl.compute_plaquette_pfaffian_flux(omegapi, p) == pytest.approx(-1.0, abs=1e-12)

    # Lieb's theorem holds for reflection-positive BCs (bc_y in {obc, pbc}) and Ly >= 3;
    # on a narrow Ly=2 tube with APBC_y (pi-flux threaded through a 2-cell circumference),
    # OBC_x exhibits exact flux-free / pi-flux spectral degeneracy and PBC_x favors pi_flux.
    if bc_y == "apbc" and Ly == 2:
        if bc_x == "obc":
            assert e0 == pytest.approx(epi, abs=1e-12)
        elif bc_x == "apbc":
            assert e0 < epi
        else:
            assert epi < e0
    else:
        assert e0 < epi


@pytest.mark.parametrize(
    "Lx,Ly,bc_x,bc_y,sector,k_val",
    [
        (4, 4, "pbc", "pbc", "flux_free", -1.0),
        (4, 2, "pbc", "obc", "flux_free", -1.0),
        (4, 2, "pbc", "obc", "pi_flux", -1.0),
        (4, 2, "obc", "obc", "flux_free", -1.0),
        (4, 3, "pbc", "apbc", "flux_free", 1.0),
        (4, 3, "apbc", "apbc", "pi_flux", -1.0),
    ],
)
def test_wick_energy_matches_independent_jw_oracle(
    Lx: int,
    Ly: int,
    bc_x: BoundaryCondition,
    bc_y: BoundaryCondition,
    sector: FluxSector,
    k_val: float,
) -> None:
    """KMF-B1 regression: scMFT Wick energy per site matches independent JW oracle to < 1e-12."""
    cyl = RealSpaceCylinderCluster(Lx=Lx, Ly=Ly, bc_x=bc_x, bc_y=bc_y)
    params = ModelParameters(K=k_val)
    seed = cyl.make_flux_sector_seed(sector=sector, params=params)

    res = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=60, tol=1e-12)
    assert res.converged, f"Pure Kitaev scMFT failed to converge: residual={res.residual}"
    assert res.energy_breakdown is not None

    e_jw = _independent_jw_matter_energy_per_site(cyl, k_val, sector=sector)
    assert res.energy_per_site == pytest.approx(e_jw, abs=1e-12)
    # Scalar double-counting identity: E_MF^G = E_BdG - E_exchange (and = 0.5 E_BdG at h=0)
    e_double_counted_sub = res.bdg_energy_per_site - (
        res.energy_breakdown.E_exchange / float(cyl.num_sites)
    )
    assert res.energy_per_site == pytest.approx(e_double_counted_sub, abs=1e-12)
    assert res.energy_per_site == pytest.approx(0.5 * res.bdg_energy_per_site, abs=1e-12)


@pytest.mark.parametrize("k_val", [-1.0, 1.0])
def test_exact_2n_spin_ed_ladder_energy_oracle(k_val: float) -> None:
    """Independent 2^8 exact spin ED matches scMFT Wick energy on 2x2 honeycomb ladders."""
    params = ModelParameters(K=k_val)

    # 1. Fully open 2x2 strip (8 spins, no non-contractible loops): exact match in flux_free
    cyl_open = RealSpaceCylinderCluster(Lx=2, Ly=2, bc_x="obc", bc_y="obc")
    e_ed_open = _independent_exact_spin_ed_energy_per_site(cyl_open, k_val)
    res_open = cyl_open.solve_inhomogeneous_scmft(
        params,
        cyl_open.make_flux_sector_seed("flux_free", params=params),
        max_iter=60,
        tol=1e-12,
    )
    assert res_open.converged
    assert res_open.energy_per_site == pytest.approx(e_ed_open, abs=1e-12)

    # 2. Periodic 2x2 two-leg ladder (8 spins): physical spin GS lies in APBC_x holonomy (-3/4)
    cyl_pbc = RealSpaceCylinderCluster(Lx=2, Ly=2, bc_x="pbc", bc_y="obc")
    cyl_apbc = RealSpaceCylinderCluster(Lx=2, Ly=2, bc_x="apbc", bc_y="obc")
    e_ed_ring = _independent_exact_spin_ed_energy_per_site(cyl_pbc, k_val)
    assert e_ed_ring == pytest.approx(-0.75 * abs(k_val), abs=1e-12)

    res_pbc = cyl_pbc.solve_inhomogeneous_scmft(
        params,
        cyl_pbc.make_flux_sector_seed("flux_free", params=params),
        max_iter=60,
        tol=1e-12,
    )
    res_apbc = cyl_apbc.solve_inhomogeneous_scmft(
        params,
        cyl_apbc.make_flux_sector_seed("flux_free", params=params),
        max_iter=60,
        tol=1e-12,
    )
    assert res_pbc.converged and res_apbc.converged
    assert res_apbc.energy_per_site == pytest.approx(e_ed_ring, abs=1e-12)
    assert res_apbc.energy_per_site < res_pbc.energy_per_site


def test_non_integrable_wick_energy_matches_energetics_and_double_counting() -> None:
    """KMF-B1 non-integrable check: matches energetics.compute_gaussian_energy and E_BdG - E_ex."""
    cyl = RealSpaceCylinderCluster(Lx=4, Ly=4, bc_x="pbc", bc_y="pbc")
    h_comp = 0.04 / np.sqrt(3.0)
    params = ModelParameters(K=1.0, Gamma=0.05, h=(h_comp, h_comp, h_comp))
    seed = cyl.make_flux_sector_seed("flux_free", params=params)

    res = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=200, tol=1e-12)
    assert res.converged
    assert res.energy_breakdown is not None

    # Compare against canonical homogeneous energetics.compute_gaussian_energy
    cell2 = make_honeycomb_2site()
    homo_state = MeanFieldState(
        U=res.state.U.mean(axis=0),
        V=res.state.V.mean(axis=0),
        lambdas=res.state.lambdas.mean(axis=0),
    )
    e_ref = compute_gaussian_energy(homo_state, cell2, params)
    assert res.energy_per_site == pytest.approx(e_ref.per_site, abs=1e-12)
    assert res.energy_breakdown.E_exchange / float(cyl.num_sites) == pytest.approx(
        e_ref.E_exchange / float(cell2.num_sublattices), abs=1e-12
    )
    assert res.energy_breakdown.E_field != 0.0

    # Scalar double-counting subtraction: E_MF^G = E_BdG - E_exchange
    e_sub = res.bdg_energy_per_site - (res.energy_breakdown.E_exchange / float(cyl.num_sites))
    assert res.energy_per_site == pytest.approx(e_sub, abs=1e-12)
    # Anti-vacuity: E_MF^G differs from raw E_BdG by E_exchange/N (~ -0.795)
    assert abs(res.energy_per_site - res.bdg_energy_per_site) > 0.7


def test_flipped_bonds_one_shot_and_self_consistent_vison_trapping() -> None:
    """Verify flipped_bonds creates two adjacent visons in one-shot assembly and self-consistent scMFT."""
    cyl = RealSpaceCylinderCluster(Lx=4, Ly=4, bc_x="pbc", bc_y="pbc")
    torus = RealSpaceTorusCluster(L=4)
    params = ModelParameters(K=-1.0)
    seed = cyl.make_flux_sector_seed("flux_free", params=params)
    cut = [(0, 0, 0)]

    # 1. One-shot assembly matches RealSpaceTorusCluster and creates exact adjacent defect pair
    A_cyl = cyl.assemble_skew_hamiltonian(params, seed, flipped_bonds=cut)
    A_tor = torus.assemble_skew_hamiltonian(params, seed, flipped_bonds=cut)
    np.testing.assert_allclose(A_cyl, A_tor, atol=1e-14)
    omega_1, _ = cyl.solve_covariance(A_cyl)
    flux_1 = cyl.compute_plaquette_fluxes(omega_1)
    defects_1 = {p for p, wp in flux_1.items() if wp < 0.0}
    assert defects_1 == {(0, 0), (1, 3)}
    for p in defects_1:
        assert cyl.compute_plaquette_pfaffian_flux(omega_1, p) == pytest.approx(-1.0, abs=1e-12)

    # 2. Self-consistent scMFT with flipped_bonds traps physical 2-vison state matching torus oracle
    res_vac = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=60, tol=1e-12)
    res_2v = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=60, tol=1e-12, flipped_bonds=cut)
    assert res_vac.converged and res_2v.converged
    assert res_2v.energy_breakdown is not None

    defects_sc = {p for p, wp in res_2v.plaquette_fluxes.items() if wp < 0.0}
    assert defects_sc == {(0, 0), (1, 3)}
    assert res_2v.energy_per_site > res_vac.energy_per_site  # Lieb positivity

    # Cross-check against independent RealSpaceTorusCluster unpinned 2-vison solve
    vac_t = InhomogeneousMeanFieldState.from_pure_kitaev(num_cells=torus.num_cells)
    vor_seed_t, _ = torus.create_unpinned_vortex_pair_seed(vac_t, (0, 0), (1, 3))
    _, st_t, met_t = torus.solve_inhomogeneous_purification(
        params, vor_seed_t, max_iter=50, tol=1e-11, flipped_bonds=None
    )
    assert met_t["converged"] is True
    e_tor_2v = compute_inhomogeneous_gaussian_energy(st_t, torus.L, params).per_site
    assert res_2v.energy_per_site == pytest.approx(e_tor_2v, abs=1e-11)

    e_sub = res_2v.bdg_energy_per_site - (res_2v.energy_breakdown.E_exchange / float(cyl.num_sites))
    assert res_2v.energy_per_site == pytest.approx(e_sub, abs=1e-12)

    # 3. Out-of-bounds flipped_bonds raises ValueError
    with pytest.raises(ValueError, match="out of bounds"):
        cyl.solve_inhomogeneous_scmft(params, seed, flipped_bonds=[(99, 0, 0)])


@pytest.mark.parametrize("k_val", [-1.0, 1.0])
def test_picard_and_diis_agree_on_moderate_gamma_field_apbc_cylinder(k_val: float) -> None:
    """S2 convergence check: both DIIS and Picard converge and agree on 4x3 APBC_y cylinder."""
    cyl = RealSpaceCylinderCluster(Lx=4, Ly=3, bc_x="pbc", bc_y="apbc")
    h_comp = 0.08 / np.sqrt(3.0)
    params = ModelParameters(K=k_val, Gamma=0.15, h=(h_comp, h_comp, h_comp))
    seed = cyl.make_flux_sector_seed(sector="flux_free", params=params)

    res_diis = cyl.solve_inhomogeneous_scmft(
        params=params,
        initial_state=seed,
        max_iter=200,
        tol=1e-8,
        accelerator="diis",
        mixing_alpha=0.5,
        lambda_step=0.25,
    )
    res_picard = cyl.solve_inhomogeneous_scmft(
        params=params,
        initial_state=seed,
        max_iter=200,
        tol=1e-8,
        accelerator="picard",
        mixing_alpha=0.5,
        lambda_step=0.25,
    )
    assert res_diis.converged, f"DIIS failed: res={res_diis.residual}"
    assert res_picard.converged, f"Picard failed: res={res_picard.residual}"
    assert res_diis.energy_breakdown is not None
    assert res_picard.energy_breakdown is not None

    assert res_diis.energy_per_site == pytest.approx(res_picard.energy_per_site, abs=1e-9)
    assert res_diis.iterations < res_picard.iterations
    np.testing.assert_allclose(
        res_diis.omega @ res_diis.omega, -np.eye(cyl.num_majoranas), atol=1e-10
    )

    e_sub = res_diis.bdg_energy_per_site - (
        res_diis.energy_breakdown.E_exchange / float(cyl.num_sites)
    )
    assert res_diis.energy_per_site == pytest.approx(e_sub, abs=1e-8)

    mean_wp_diis = float(np.mean(list(res_diis.plaquette_fluxes.values())))
    mean_wp_picard = float(np.mean(list(res_picard.plaquette_fluxes.values())))
    assert mean_wp_diis == pytest.approx(mean_wp_picard, abs=1e-7)
    assert 0.85 < mean_wp_diis <= 1.0 + 1e-10


@pytest.mark.parametrize(
    "Ly,bc_y,temp",
    [(2, "obc", 0.02), (3, "pbc", 0.0), (3, "apbc", 0.0)],
)
def test_non_integrable_kg_field_scmft_converges_on_ladder_and_cylinder(
    Ly: int, bc_y: BoundaryCondition, temp: float
) -> None:
    """Inhomogeneous 4-Majorana scMFT converges cleanly at nonzero Gamma and h_[111].

    Open-boundary strips (bc_y='obc') host dangling edge gauge Majoranas b_i^x whose KKT gauge
    constraint pins the edge doublet onto a zero-energy crossing; small thermal smearing
    (temp > 0) smoothly resolves the fractional edge occupation and preserves E_MF^G = E_BdG - E_ex.
    """
    cyl = RealSpaceCylinderCluster(Lx=4, Ly=Ly, bc_x="pbc", bc_y=bc_y)
    h_comp = 0.04 / np.sqrt(3.0)
    params = ModelParameters(K=1.0, Gamma=0.05, h=(h_comp, h_comp, h_comp))
    seed = cyl.make_flux_sector_seed(sector="flux_free", params=params)

    res = cyl.solve_inhomogeneous_scmft(
        params=params,
        initial_state=seed,
        max_iter=200,
        tol=1e-8,
        mixing_alpha=0.5,
        lambda_step=0.25,
        temperature=temp,
    )
    assert res.converged, f"Did not converge: residual={res.residual}"
    assert res.energy_breakdown is not None
    np.testing.assert_allclose(res.omega, -res.omega.T, atol=1e-12)
    if temp == 0.0:
        np.testing.assert_allclose(res.omega @ res.omega, -np.eye(cyl.num_majoranas), atol=1e-10)
    e_sub = res.bdg_energy_per_site - (res.energy_breakdown.E_exchange / float(cyl.num_sites))
    assert res.energy_per_site == pytest.approx(e_sub, abs=1e-8)
    mean_wp = float(np.mean(list(res.plaquette_fluxes.values())))
    assert 0.5 < mean_wp <= 1.0 + 1e-10


def test_regular_2leg_ladder_isomorphic_to_sorensen_two_leg_geometry_and_spin_ed() -> None:
    """R1 oracle: regular_2leg_ladder matches arXiv:2007.07259 spectrum and 2^8 / 2^12 spin ED."""
    paulis = {"x": SIGMA_X, "y": SIGMA_Y, "z": SIGMA_Z}
    paulis_int = {1: SIGMA_X, 2: SIGMA_Y, 3: SIGMA_Z}

    # 1. Full 2^8 = 256-state spectrum isomorphism against Sorensen alternating x/y legs + z rungs
    for periodic in (True, False):
        n_rungs = 4
        n_sites = 2 * n_rungs
        h_sorensen = sparse.csr_matrix((1 << n_sites, 1 << n_sites), dtype=np.complex128)
        for r in range(n_rungs):
            # Vertical z-rung between leg 0 (2*r) and leg 1 (2*r + 1)
            h_sorensen = h_sorensen + _sparse_pauli_string(
                n_sites, {2 * r: paulis["z"], 2 * r + 1: paulis["z"]}
            )
            if not periodic and r == n_rungs - 1:
                continue
            r_next = (r + 1) % n_rungs
            for leg in (0, 1):
                axis = "x" if (r + leg) % 2 == 0 else "y"
                h_sorensen = h_sorensen + _sparse_pauli_string(
                    n_sites, {2 * r + leg: paulis[axis], 2 * r_next + leg: paulis[axis]}
                )

        cyl = RealSpaceCylinderCluster(
            Lx=n_rungs, Ly=1, bc_x="pbc" if periodic else "obc", geometry="regular_2leg_ladder"
        )
        h_armchair = sparse.csr_matrix((1 << n_sites, 1 << n_sites), dtype=np.complex128)
        for r in range(n_rungs):
            s_a = cyl.site_index(r, 0, 0)
            for d1, d2, gamma in cyl.bond_displacements:
                resolved = cyl.resolve_neighbor(r, 0, d1, d2)
                if resolved is None:
                    continue
                t1, t2, _ = resolved
                s_b = cyl.site_index(t1, t2, 1)
                h_armchair = h_armchair + _sparse_pauli_string(
                    n_sites, {s_a: paulis_int[gamma], s_b: paulis_int[gamma]}
                )

        w_sorensen = np.linalg.eigvalsh(h_sorensen.toarray())
        w_armchair, v_armchair = np.linalg.eigh(h_armchair.toarray())
        np.testing.assert_allclose(w_armchair, w_sorensen, atol=1e-12)

        # Verify Eq. (30) W_p = sigma_{A_r}^y sigma_{A_{r+1}}^z sigma_{A_{r+2}}^x
        #                        sigma_{B_r}^x sigma_{B_{r+1}}^z sigma_{B_{r+2}}^y
        # commutes with H_K and has exact ground-state expectation +1 on all active hexagons
        h_dense = h_armchair.toarray()
        psi0 = v_armchair[:, 0]
        for r, _ in cyl.active_plaquettes():
            r1, r2 = (r + 1) % n_rungs, (r + 2) % n_rungs
            wp_op = _sparse_pauli_string(
                n_sites,
                {
                    cyl.site_index(r, 0, 0): SIGMA_Y,
                    cyl.site_index(r1, 0, 0): SIGMA_Z,
                    cyl.site_index(r2, 0, 0): SIGMA_X,
                    cyl.site_index(r, 0, 1): SIGMA_X,
                    cyl.site_index(r1, 0, 1): SIGMA_Z,
                    cyl.site_index(r2, 0, 1): SIGMA_Y,
                },
            ).toarray()
            np.testing.assert_allclose(h_dense @ wp_op - wp_op @ h_dense, 0.0, atol=1e-12)
            assert float(np.real(np.vdot(psi0, wp_op @ psi0))) == pytest.approx(1.0, abs=1e-12)

    # 2. Exact 2^8 (Lx=4, N=8) and 2^12 (Lx=6, N=12) spin-ED vs scMFT Wick energy (< 1e-12)
    cases: list[tuple[int, BoundaryCondition, float]] = [
        (4, "apbc", -0.8660254037844386),
        (4, "obc", -0.7694208842938134),
        (6, "pbc", -0.8440825170413295),
        (6, "obc", -0.7923006791642073),
    ]
    for k_val in (-1.0, 1.0):
        params = ModelParameters(K=k_val)
        for lx, bc_x, expected_e in cases:
            cyl = RealSpaceCylinderCluster(Lx=lx, Ly=1, bc_x=bc_x, geometry="regular_2leg_ladder")
            e_ed = _independent_exact_spin_ed_energy_per_site(cyl, k_val)
            assert e_ed == pytest.approx(expected_e, abs=1e-12)

            seed = cyl.make_flux_sector_seed("flux_free", params=params)
            res = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=60, tol=1e-12)
            assert res.converged, f"Failed on Lx={lx}, bc_x={bc_x}, K={k_val}: res={res.residual}"
            assert res.energy_breakdown is not None
            assert res.energy_per_site == pytest.approx(e_ed, abs=1e-12)
            assert res.energy_per_site == pytest.approx(
                _independent_jw_matter_energy_per_site(cyl, k_val, "flux_free"), abs=1e-12
            )
            e_sub = res.bdg_energy_per_site - (
                res.energy_breakdown.E_exchange / float(cyl.num_sites)
            )
            assert res.energy_per_site == pytest.approx(e_sub, abs=1e-12)


@pytest.mark.parametrize("bc_x", ["pbc", "apbc", "obc"])
def test_regular_2leg_ladder_eq30_flux_sectors_and_validation(bc_x: BoundaryCondition) -> None:
    """Verify Eq. (30) hexagon counts, W_p = +1 / -1 link & Pfaffian fluxes, and input guards."""
    lx = 6
    cyl = RealSpaceCylinderCluster(Lx=lx, Ly=1, bc_x=bc_x, geometry="regular_2leg_ladder")
    expected_plaq = lx - 2 if bc_x == "obc" else lx
    assert len(cyl.active_plaquettes()) == expected_plaq

    params = ModelParameters(K=1.0)
    sector_cases: tuple[tuple[FluxSector, float], ...] = (
        ("flux_free", 1.0),
        ("pi_flux", -1.0),
    )
    for sector, expected_wp in sector_cases:
        seed = cyl.make_flux_sector_seed(sector=sector, params=params)
        res = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=60, tol=1e-12)
        assert res.converged
        assert res.pfaffian_plaquette_fluxes is not None
        assert set(res.plaquette_fluxes.keys()) == set(cyl.active_plaquettes())
        assert set(res.pfaffian_plaquette_fluxes.keys()) == set(cyl.active_plaquettes())
        for p in cyl.active_plaquettes():
            assert res.plaquette_fluxes[p] == pytest.approx(expected_wp, abs=1e-12)
            assert res.pfaffian_plaquette_fluxes[p] == pytest.approx(expected_wp, abs=1e-12)

    # Validation guards for regular_2leg_ladder
    with pytest.raises(ValueError, match="Ly == 1"):
        RealSpaceCylinderCluster(Lx=4, Ly=2, bc_x="pbc", geometry="regular_2leg_ladder")
    with pytest.raises(ValueError, match="even Lx"):
        cyl_odd = RealSpaceCylinderCluster(Lx=5, Ly=1, bc_x="pbc", geometry="regular_2leg_ladder")
        cyl_odd.make_flux_sector_seed("pi_flux")
    cyl_min = RealSpaceCylinderCluster(Lx=2, Ly=1, bc_x="pbc", geometry="regular_2leg_ladder")
    assert cyl_min.active_plaquettes() == []
    with pytest.raises(ValueError, match="incomplete"):
        cyl_min.compute_plaquette_pfaffian_flux(
            np.zeros((cyl_min.num_majoranas, cyl_min.num_majoranas)), (0, 0)
        )


@pytest.mark.parametrize("bc_x", ["pbc", "obc"])
@pytest.mark.parametrize("phi_over_pi", [0.05, 0.95])
def test_regular_2leg_ladder_strict_t0_non_integrable_diis_convergence(
    bc_x: BoundaryCondition, phi_over_pi: float
) -> None:
    """Authentic regular_2leg_ladder converges at strict T=0 across AFM/FM KG + h_[111] sweeps."""
    cyl = RealSpaceCylinderCluster(Lx=6, Ly=1, bc_x=bc_x, geometry="regular_2leg_ladder")
    phi = phi_over_pi * np.pi
    h_comp = 0.04 / np.sqrt(3.0)
    params = ModelParameters(K=float(np.cos(phi)), Gamma=float(np.sin(phi)), h=(h_comp,) * 3)
    seed = cyl.make_flux_sector_seed("flux_free", params=params)

    res = cyl.solve_inhomogeneous_scmft(
        params=params,
        initial_state=seed,
        max_iter=200,
        tol=1e-10,
        accelerator="diis",
        temperature=0.0,
    )
    assert res.converged, (
        f"Strict T=0 DIIS failed (bc_x={bc_x}, phi={phi_over_pi}pi): {res.residual}"
    )
    assert res.energy_breakdown is not None
    assert res.pfaffian_plaquette_fluxes is not None
    np.testing.assert_allclose(res.omega @ res.omega, -np.eye(cyl.num_majoranas), atol=1e-10)
    e_sub = res.bdg_energy_per_site - (res.energy_breakdown.E_exchange / float(cyl.num_sites))
    assert res.energy_per_site == pytest.approx(e_sub, abs=1e-9)
    mean_pf = float(np.mean(list(res.pfaffian_plaquette_fluxes.values())))
    assert 0.5 < mean_pf <= 1.0 + 1e-10


def test_negative_temperature_validation_and_pfaffian_vs_link_flux_distinction() -> None:
    """R2 checks: temperature < 0 raises ValueError; Pfaffian W_p diverges from link product."""
    cyl = RealSpaceCylinderCluster(Lx=4, Ly=3, bc_x="pbc", bc_y="apbc")
    h_comp = 0.08 / np.sqrt(3.0)
    params = ModelParameters(K=1.0, Gamma=0.15, h=(h_comp, h_comp, h_comp))
    seed = cyl.make_flux_sector_seed("flux_free", params=params)
    A = cyl.assemble_skew_hamiltonian(params, seed)

    for bad_t in (-1e-6, -0.1, float("nan"), float("-inf")):
        with pytest.raises(ValueError, match="temperature"):
            cyl.solve_covariance(A, temperature=bad_t)
        with pytest.raises(ValueError, match="temperature"):
            cyl.solve_inhomogeneous_scmft(params, seed, temperature=bad_t)

    res = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=200, tol=1e-9)
    assert res.converged
    assert res.pfaffian_plaquette_fluxes is not None
    assert set(res.pfaffian_plaquette_fluxes.keys()) == set(res.plaquette_fluxes.keys())
    mean_link = float(np.mean(list(res.plaquette_fluxes.values())))
    mean_pf = float(np.mean(list(res.pfaffian_plaquette_fluxes.values())))
    # At moderate (Gamma=0.15, h=0.08), 12-Majorana Pfaffian W_p exceeds factorized prod u_b (~4%)
    assert mean_pf > mean_link + 0.02
    assert mean_pf <= 1.0 + 1e-10


def test_diis_residual_spike_triggers_reset_and_picard_fallback(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """R2 check: >5x residual spike after >=2 DIIS steps resets Anderson history cleanly."""
    cyl = RealSpaceCylinderCluster(Lx=4, Ly=1, bc_x="apbc", geometry="regular_2leg_ladder")
    h_comp = 0.04 / np.sqrt(3.0)
    params = ModelParameters(K=1.0, Gamma=0.10, h=(h_comp, h_comp, h_comp))
    seed = cyl.make_flux_sector_seed("flux_free", params=params)

    reset_calls = 0
    step_calls = 0

    class _SpikingAnderson(JointAndersonSolver):
        def reset(self) -> None:
            nonlocal reset_calls
            reset_calls += 1
            super().reset()

        def step(
            self,
            x: np.ndarray,
            phi_x: np.ndarray,
            residual_fn: Callable[[np.ndarray], np.ndarray] | None = None,
        ) -> tuple[np.ndarray, int]:
            nonlocal step_calls
            step_calls += 1
            x_next, status = super().step(x, phi_x, residual_fn=residual_fn)
            if step_calls == 2:
                # Inject a bounded-norm perturbation (< 20 * pic_norm) that causes a >5x spike
                pic = phi_x - x
                return x - 12.0 * pic, status
            return x_next, status

    monkeypatch.setattr(rsc_mod, "JointAndersonSolver", _SpikingAnderson)
    res = cyl.solve_inhomogeneous_scmft(params, seed, max_iter=200, tol=1e-9, accelerator="diis")
    assert reset_calls >= 1, "Residual-spike safeguard did not reset JointAndersonSolver"
    assert res.converged, f"Solver failed to recover after DIIS reset: residual={res.residual}"
