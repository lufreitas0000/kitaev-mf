"""Unit tests for generalized Lx x Ly honeycomb ladder/cylinder 4-Majorana scMFT."""

from __future__ import annotations

import numpy as np
import pytest

from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.services.real_space import RealSpaceTorusCluster
from kitaev_mf.services.real_space_cylinder import RealSpaceCylinderCluster


def test_pbc_pbc_square_cylinder_matches_torus_exactly() -> None:
    """RealSpaceCylinderCluster(L, L, pbc, pbc) must match RealSpaceTorusCluster(L) identically."""
    L = 4
    params = ModelParameters(K=-1.0, Gamma=0.15, h=(0.05, 0.05, 0.05))
    torus = RealSpaceTorusCluster(L=L)
    cyl = RealSpaceCylinderCluster(Lx=L, Ly=L, bc_x="pbc", bc_y="pbc")

    seed = cyl.make_flux_sector_seed(sector="flux_free")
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


@pytest.mark.parametrize("Ly", [2, 3, 4])
@pytest.mark.parametrize("bc_x", ["pbc", "apbc", "obc"])
@pytest.mark.parametrize("bc_y", ["obc", "pbc"])
def test_plaquette_counts_and_flux_sectors_across_ly(Ly: int, bc_x: str, bc_y: str) -> None:
    """Verify exact plaquette counts, W_p=+1 flux-free invariance under APBC_x, and W_p=-1 pi-flux."""
    Lx = 6
    cyl = RealSpaceCylinderCluster(Lx=Lx, Ly=Ly, bc_x=bc_x, bc_y=bc_y)  # type: ignore[arg-type]
    expected_plaquettes = (Lx - 1 if bc_x == "obc" else Lx) * (Ly - 1 if bc_y == "obc" else Ly)
    assert len(cyl.active_plaquettes()) == expected_plaquettes

    params_k = ModelParameters(K=-1.0)

    # Flux-free sector: W_p == +1 on every active hexagon even under APBC_x twist
    seed_0 = cyl.make_flux_sector_seed(sector="flux_free")
    A0 = cyl.assemble_skew_hamiltonian(params_k, seed_0)
    omega0, e0 = cyl.solve_covariance(A0)
    flux0 = cyl.compute_plaquette_fluxes(omega0)
    for p, wp in flux0.items():
        assert wp == pytest.approx(1.0, abs=1e-12)
        assert cyl.compute_plaquette_pfaffian_flux(omega0, p) == pytest.approx(1.0, abs=1e-12)

    # Pi-flux sector: W_p == -1 on every active hexagon and strictly higher energy (Lieb's theorem)
    seed_pi = cyl.make_flux_sector_seed(sector="pi_flux")
    Api = cyl.assemble_skew_hamiltonian(params_k, seed_pi)
    omegapi, epi = cyl.solve_covariance(Api)
    fluxpi = cyl.compute_plaquette_fluxes(omegapi)
    for p, wp in fluxpi.items():
        assert wp == pytest.approx(-1.0, abs=1e-12)
        assert cyl.compute_plaquette_pfaffian_flux(omegapi, p) == pytest.approx(-1.0, abs=1e-12)

    assert e0 < epi


@pytest.mark.parametrize("Ly,bc_y,temp", [(2, "obc", 0.02), (3, "pbc", 0.0)])
def test_non_integrable_kg_field_scmft_converges_on_ladder_and_cylinder(
    Ly: int, bc_y: str, temp: float
) -> None:
    """Inhomogeneous 4-Majorana scMFT converges cleanly at nonzero Gamma and h_[111].

    Open-boundary strips (bc_y='obc') host dangling edge gauge Majoranas b_i^x with zero
    unperturbed bond coupling; small thermal smearing (temp > 0) smoothly resolves edge degeneracy.
    """
    cyl = RealSpaceCylinderCluster(Lx=4, Ly=Ly, bc_x="pbc", bc_y=bc_y)  # type: ignore[arg-type]
    h_comp = 0.04 / np.sqrt(3.0)
    params = ModelParameters(K=1.0, Gamma=0.05, h=(h_comp, h_comp, h_comp))
    seed = cyl.make_flux_sector_seed(sector="flux_free")

    res = cyl.solve_inhomogeneous_scmft(
        params=params,
        initial_state=seed,
        max_iter=200,
        tol=1e-7,
        mixing_alpha=0.5,
        lambda_step=0.25,
        temperature=temp,
    )
    assert res.converged, f"Did not converge: residual={res.residual}"
    np.testing.assert_allclose(res.omega, -res.omega.T, atol=1e-12)
    if temp == 0.0:
        np.testing.assert_allclose(res.omega @ res.omega, -np.eye(cyl.num_majoranas), atol=1e-10)
    mean_wp = float(np.mean(list(res.plaquette_fluxes.values())))
    assert 0.5 < mean_wp <= 1.0 + 1e-10
