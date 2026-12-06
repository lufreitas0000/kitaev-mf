"""Track F4-04 (`kitaev-mf#30` / `IDEA-001`): Closed-form auxiliary BZ integral & error budget.

Resolves `IDEA-001` analytically by reducing the zero-field pure-Kitaev auxiliary KKT scMFT
linear response and third-order cubic Majorana Dirac mass to exact 1D elliptic Brillouin-zone
integrals and the Borwein-Nuyens-Straub-Wan (2011) 3-step planar walk constant `W_3(1)`:

1. Exact zero-field bond correlator `v = |u_0| = W_3(1) / 3` and flat gauge-dimer energy
   `E_g = 2 |K| v` (`2 E_g = 4 |K| v = 2.099462983402525 |K|`).
2. Exact 1D complete-elliptic-integral honeycomb-DOS resolvent
   `I_0(v) = int_0^3 rho_hc(x) / (x + v) dx` evaluated via cancellation-free `ellipkm1` +
   high-order Gauss-Legendre quadrature (`< 1e-15` vs 45-digit `mpmath`), yielding:
   - `J_mg = (1 / |K|) * [1/6 + (3 - v) / 6 * I_0(v)]`,
   - exact per-site auxiliary Pauli susceptibility
     `chi_MF = 2 J_mg / (1 + 2 |K| (2v - 1) J_mg) = 0.7536203134314784 |K|^{-1}`,
   - exact KKT multiplier slope `r_lambda = 4 |K| v chi_MF` (`||lambda*||_2 / h = sqrt(2) r_lambda
     = 2.2375658014969384`, refuting the legacy empirical guess `sqrt(5) = 2.2360679775`),
   - exact canonical `[111]` cubic Dirac gap coefficient
     `c_MF^cont = 16 J_mg / (|K|^2 v (1 + 2 |K| (2v - 1) J_mg)^3) = 10.641799801488216 |K|^{-2}`.
3. Explicit normalization audit (`Delta_can = 4 Delta_K^MF = 2 |m_Dirac|`, `[111]` Pauli vs
   `S = sigma / 2` `conventions-v3.0`), chirality/angular/velocity diagnostics, `P_phys H_lam P_phys = 0`
   verification, and complete `#30` / `X-05` error-budget structure.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from math import pi, sqrt
from pathlib import Path
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from scipy.special import ellipkm1, gamma

from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.services.cubic_gap_perturbation import K_DIRAC
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.external_chi_anchors import (
    ExternalSusceptibilityAnchor,
    load_kitaev_numerics_chi_anchors,
)
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian
from kitaev_mf.services.observables import compute_sublattice_magnetizations
from kitaev_mf.services.projection_oracles import build_fock_majorana_operators
from kitaev_mf.services.seeds import make_qsl_seed
from kitaev_mf.services.solver import solve_self_consistent_mean_field

# Uncontrolled static scalar-denominator reference from legacy `t15`: 4 / (0.2641)^2
T15_SCALAR_FLUX_GAP_REF = 0.2641
T15_SCALAR_CUBIC_COEFF_111 = 4.0 / (T15_SCALAR_FLUX_GAP_REF**2)
HC01_FINITE_H_CONTINUUM_REF = 10.641666
PHASE1_LEGACY_FIT_CANONICAL_REF = 4.0 * 2.5921


@dataclass(frozen=True, slots=True)
class AuxiliaryKKTContinuumResult:
    """Exact continuum (`h -> 0, N_k -> inf`) auxiliary KKT scMFT constants (`IDEA-001`)."""

    K_abs: float
    w3_borwein: float
    w3_quad: float
    dos_norm_err: float
    w3_quad_diff: float
    v_matter: float
    gauge_dimer_e_g: float
    gauge_dimer_gap_can: float
    i0_resolvent: float
    j_mg_bubble: float
    chi_mf_pauli_per_site: float
    chi_mf_pauli_per_cell: float
    chi_mf_spin_half_per_site: float
    r_lambda: float
    norm_lambda_over_h_2site: float
    norm_lambda_vs_sqrt5_rel_diff: float
    r_alpha: float
    c_mf_canonical_111: float
    c_mf_bloch_111: float
    c_mf_positive_mass_111: float
    c_mf_canonical_xyz: float
    c_mf_canonical_111_spin_half: float


@dataclass(frozen=True, slots=True)
class DiscreteMeshAnalyticResult:
    """Exact linear-response auxiliary KKT constants on a finite `N_k x N_k` Monkhorst-Pack mesh."""

    nk: int
    K_abs: float
    hits_dirac_points: bool
    v_matter: float
    gauge_dimer_gap_can: float
    i0_resolvent: float
    j_mg_bubble: float
    chi_mf_pauli_per_site: float
    chi_mf_pauli_per_cell: float
    r_lambda: float
    norm_lambda_over_h_2site: float
    r_alpha: float
    c_mf_canonical_111: float


@dataclass(frozen=True, slots=True)
class ChiralityNormalizationAudit:
    """Direct scMFT audit of signed Dirac mass, chirality, `[1,1,0]` zero mass & velocity."""

    h_mag: float
    nk: int
    m_signed_pos111_over_h3: float
    m_signed_neg111_over_h3: float
    m_signed_11m1_over_h3: float
    m_signed_110_over_h3: float
    delta_can_pos111_over_h3: float
    delta_bloch_pos111_over_h3: float
    band_sep_vs_two_mass_diff: float
    fixed_k_110_node_shift_gap: float
    velocity_renorm_coeff_h2: float
    p_phys_h_lambda_p_phys_norm: float


@dataclass(frozen=True, slots=True)
class HellmannFeynmanChiCheck:
    """Finite-difference verification of `e(h) - e(0) = -1/2 chi h^2` and `m(h) = chi h`."""

    nk: int
    h_grid: tuple[float, ...]
    chi_analytic_per_site: float
    chi_from_energy_by_h: dict[float, float]
    chi_from_mag_by_h: dict[float, float]
    chi_energy_richardson: float
    chi_mag_richardson: float
    energy_vs_analytic_diff: float
    mag_vs_analytic_diff: float


@dataclass(frozen=True, slots=True)
class SusceptibilityComparisonRow:
    """Side-by-side comparison of exact finite-torus ED vs continuum auxiliary KKT `chi`."""

    n_sites: int
    nx: int
    ny: int
    g0: int
    flux_sector_note: str
    ed_chi_iso_pauli: float
    ed_chi_adiab_pauli: float
    ed_chi_iso_spin_half: float
    ed_chi_adiab_spin_half: float
    mf_chi_pauli: float
    mf_chi_spin_half: float
    ratio_ed_iso_over_mf: float
    ratio_ed_adiab_over_mf: float


@dataclass(frozen=True, slots=True)
class X05PhysicalCubicMassSlot:
    """Explicit contract slot for physical `C_phys` from `kitaev-walk-geometry#16` (`X-05`)."""

    contract_id: str
    source_repo: str
    tracking_issue: str
    status: Literal["blocked_on_upstream_kitaev_walk_geometry_16", "verified"]
    c_phys_canonical_111: float | None
    c_phys_canonical_xyz: float | None
    source_git_sha: str | None
    source_sha256: str | None
    discrepancy_guard_note: str


@dataclass(frozen=True, slots=True)
class Issue30ErrorBudget:
    """Complete quantitative `#30` error budget separating auxiliary KKT, scalar proxy & ED."""

    continuum_analytic: AuxiliaryKKTContinuumResult
    susceptibility_rows: tuple[SusceptibilityComparisonRow, ...]
    hc01_finite_h_continuum_ref: float
    hc01_vs_exact_h0_diff: float
    phase1_legacy_fit_ref: float
    phase1_vs_exact_rel_diff: float
    t15_scalar_proxy_111: float
    t15_over_mf_ratio: float
    x05_physical_slot: X05PhysicalCubicMassSlot
    chi_source_mode: str
    chi_source_sha256: str
    chi_source_path: str | None


def borwein_w3_one() -> float:
    """Exact Borwein-Nuyens-Straub-Wan (2011, Example 5) Gamma closed form for `W_3(1)`."""
    g13 = float(gamma(1.0 / 3.0))
    c2 = float(2.0 ** (1.0 / 3.0))
    return float((3.0 * c2 / (16.0 * (pi**4))) * (g13**6) + (32.0 * (pi**2)) / (c2 * (g13**6)))


def honeycomb_dos_elliptic(x: NDArray[np.float64]) -> NDArray[np.float64]:
    """Exact normalized honeycomb DOS `rho_hc(x)` for `x = |f(k)| in (0, 3) \\ {1}`."""
    x_arr = np.asarray(x, dtype=np.float64)
    out = np.zeros_like(x_arr, dtype=np.float64)
    left = (x_arr > 0.0) & (x_arr < 1.0)
    right = (x_arr > 1.0) & (x_arr < 3.0)
    if np.any(left):
        xl = x_arr[left]
        sl = 1.0 - xl
        z0 = 0.25 * (2.0 + sl) * ((2.0 - sl) ** 3)
        mc = (sl**3 * (4.0 - sl)) / (4.0 * z0)
        out[left] = (2.0 * xl / ((pi**2) * np.sqrt(z0))) * ellipkm1(mc)
    if np.any(right):
        xr = x_arr[right]
        sr = xr - 1.0
        z0 = 4.0 * xr
        mc = (sr**3 * (4.0 + sr)) / (16.0 * xr)
        out[right] = (2.0 * xr / ((pi**2) * np.sqrt(z0))) * ellipkm1(mc)
    return out


def integrate_against_honeycomb_dos(
    func: Callable[[NDArray[np.float64]], NDArray[np.float64]],
    *,
    n_gl: int = 256,
) -> float:
    """Integrate `func(x) * rho_hc(x)` over `[0, 3]` to ~15 digits via quartic-stretched GL."""
    if n_gl < 32:
        raise ValueError(f"n_gl must be >= 32 for 12+ digit accuracy, got {n_gl}")
    xi, wi = np.polynomial.legendre.leggauss(n_gl)
    t = 0.5 * (xi + 1.0)
    wt = 0.5 * wi

    # Left branch x = 1 - t^4 (ds = 4 t^3 dt removes the log van Hove singularity smoothly)
    s_l = t**4
    x_l = 1.0 - s_l
    z0_l = 0.25 * (2.0 + s_l) * ((2.0 - s_l) ** 3)
    mc_l = (s_l**3 * (4.0 - s_l)) / (4.0 * z0_l)
    rho_l = (2.0 * x_l / ((pi**2) * np.sqrt(z0_l))) * ellipkm1(mc_l)
    val_l = float(np.sum(wt * 4.0 * (t**3) * func(x_l) * rho_l))

    # Right branch x = 1 + 2 t^4 (ds = 8 t^3 dt)
    s_r = 2.0 * (t**4)
    x_r = 1.0 + s_r
    z0_r = 4.0 * x_r
    mc_r = (s_r**3 * (4.0 + s_r)) / (16.0 * x_r)
    rho_r = (2.0 * x_r / ((pi**2) * np.sqrt(z0_r))) * ellipkm1(mc_r)
    val_r = float(np.sum(wt * 8.0 * (t**3) * func(x_r) * rho_r))
    return val_l + val_r


def compute_auxiliary_kkt_continuum(
    *, K: float = -1.0, n_gl: int = 256
) -> AuxiliaryKKTContinuumResult:
    """Evaluate exact continuum (`h -> 0, N_k -> inf`) auxiliary KKT constants (`IDEA-001`)."""
    k_abs = abs(float(K))
    if k_abs <= 0.0:
        raise ValueError(f"Kitaev coupling |K| must be strictly positive, got {K}")
    w3_bor = borwein_w3_one()
    dos_norm = integrate_against_honeycomb_dos(lambda x: np.ones_like(x), n_gl=n_gl)
    w3_quad = integrate_against_honeycomb_dos(lambda x: x, n_gl=n_gl)
    v = w3_bor / 3.0
    e_g = 2.0 * k_abs * v
    i0 = integrate_against_honeycomb_dos(lambda x: 1.0 / (x + v), n_gl=n_gl)

    j_mg = ((1.0 / 6.0) + ((3.0 - v) / 6.0) * i0) / k_abs
    denom = 1.0 + 2.0 * k_abs * (2.0 * v - 1.0) * j_mg
    chi_pauli = 2.0 * j_mg / denom
    r_lam = 4.0 * k_abs * v * chi_pauli
    r_alpha = -2.0 / denom
    norm_lam_2 = sqrt(2.0) * r_lam
    c_can_111 = 2.0 * (r_alpha**2) * r_lam / (e_g**2)

    return AuxiliaryKKTContinuumResult(
        K_abs=k_abs,
        w3_borwein=w3_bor,
        w3_quad=w3_quad,
        dos_norm_err=abs(dos_norm - 1.0),
        w3_quad_diff=abs(w3_quad - w3_bor),
        v_matter=v,
        gauge_dimer_e_g=e_g,
        gauge_dimer_gap_can=2.0 * e_g,
        i0_resolvent=i0,
        j_mg_bubble=j_mg,
        chi_mf_pauli_per_site=chi_pauli,
        chi_mf_pauli_per_cell=2.0 * chi_pauli,
        chi_mf_spin_half_per_site=0.25 * chi_pauli,
        r_lambda=r_lam,
        norm_lambda_over_h_2site=norm_lam_2,
        norm_lambda_vs_sqrt5_rel_diff=(norm_lam_2 - sqrt(5.0)) / sqrt(5.0),
        r_alpha=r_alpha,
        c_mf_canonical_111=c_can_111,
        c_mf_bloch_111=0.25 * c_can_111,
        c_mf_positive_mass_111=0.5 * c_can_111,
        c_mf_canonical_xyz=3.0 * sqrt(3.0) * c_can_111,
        # Under S = sigma / 2 (`conventions-v3.0`), h_P = h_S / 2 and |K| = J_S / 4 =>
        # h_P^3 / |K|^2 = (h_S^3 / 8) / (J_S^2 / 16) = 2 * h_S^3 / J_S^2.
        c_mf_canonical_111_spin_half=2.0 * c_can_111,
    )


def evaluate_discrete_mesh_analytic(nk: int, *, K: float = -1.0) -> DiscreteMeshAnalyticResult:
    """Evaluate exact linear-response auxiliary KKT formula on a finite `nk x nk` BZ mesh."""
    if nk < 2:
        raise ValueError(f"nk must be >= 2, got {nk}")
    k_abs = abs(float(K))
    k1 = np.arange(nk, dtype=np.float64) / float(nk)
    kk1, kk2 = np.meshgrid(k1, k1, indexing="ij")
    abs_f = np.abs(1.0 + np.exp(-2.0j * pi * kk2) + np.exp(-2.0j * pi * kk1))
    v = float(np.mean(abs_f)) / 3.0
    e_g = 2.0 * k_abs * v
    i0 = float(np.mean(1.0 / (abs_f + v)))
    j_mg = float(np.mean((1.0 + abs_f / 3.0) / (2.0 * k_abs * (abs_f + v))))
    denom = 1.0 + 2.0 * k_abs * (2.0 * v - 1.0) * j_mg
    chi_pauli = 2.0 * j_mg / denom
    r_lam = 4.0 * k_abs * v * chi_pauli
    r_alpha = -2.0 / denom
    c_can_111 = 2.0 * (r_alpha**2) * r_lam / (e_g**2)
    return DiscreteMeshAnalyticResult(
        nk=nk,
        K_abs=k_abs,
        hits_dirac_points=(nk % 3 == 0),
        v_matter=v,
        gauge_dimer_gap_can=2.0 * e_g,
        i0_resolvent=i0,
        j_mg_bubble=j_mg,
        chi_mf_pauli_per_site=chi_pauli,
        chi_mf_pauli_per_cell=2.0 * chi_pauli,
        r_lambda=r_lam,
        norm_lambda_over_h_2site=sqrt(2.0) * r_lam,
        r_alpha=r_alpha,
        c_mf_canonical_111=c_can_111,
    )


def extrapolate_discrete_analytic_to_continuum(
    nk_grid: Sequence[int] = (49, 73, 97, 145, 193),
    *,
    K: float = -1.0,
) -> tuple[float, float, float]:
    """Extrapolate non-Dirac `nk` meshes via `(1/nk^3, 1/nk^4, 1/nk^5, ...)` to `N_k -> inf`."""
    if len(nk_grid) < 4:
        raise ValueError("Need at least 4 non-Dirac mesh sizes for asymptotic extrapolation")
    if any(nk % 3 == 0 for nk in nk_grid):
        raise ValueError("Asymptotic O(1/nk^3) extrapolation requires non-Dirac meshes (3 nmid nk)")
    res = [evaluate_discrete_mesh_analytic(nk, K=K) for nk in nk_grid]
    m = len(res)
    ns = np.array([float(r.nk) for r in res], dtype=np.float64)
    v_mat = np.column_stack([np.ones(m)] + [ns ** (-p) for p in range(3, 3 + m - 1)])
    c_ext = float(np.linalg.solve(v_mat, np.array([r.c_mf_canonical_111 for r in res]))[0])
    chi_ext = float(np.linalg.solve(v_mat, np.array([r.chi_mf_pauli_per_site for r in res]))[0])
    lam_ext = float(np.linalg.solve(v_mat, np.array([r.norm_lambda_over_h_2site for r in res]))[0])
    return c_ext, chi_ext, lam_ext


def verify_p_phys_h_lambda_vanishes(lambdas: Sequence[float] = (0.7, -1.1, 0.9)) -> float:
    """Verify exact 1-site Fock operator identity `P_phys H_lambda P_phys == 0`."""
    if len(lambdas) != 3:
        raise ValueError("Expected 3-component site Lagrange multiplier vector")
    majs = build_fock_majorana_operators(1)
    dim = 4
    eye4 = np.eye(dim, dtype=np.complex128)
    d_op = majs[0] @ majs[1] @ majs[2] @ majs[3]
    p_phys = 0.5 * (eye4 + d_op)
    # In kitaev-mf basis, G^a_op = (i/4) c^T G^a c commutes with D and vanishes identically on D=+1!
    from kitaev_mf.domain.constants import G_MATRICES

    h_lam = np.zeros((dim, dim), dtype=np.complex128)
    for a in (1, 2, 3):
        g_m = G_MATRICES[a]
        lam_a = float(lambdas[a - 1])
        for mu in range(4):
            for nu in range(4):
                if g_m[mu, nu] != 0.0:
                    h_lam += (0.25j * lam_a * g_m[mu, nu]) * (majs[mu] @ majs[nu])
    return float(np.max(np.abs(p_phys @ h_lam @ p_phys)))


def audit_normalization_and_chirality(
    *, h_mag: float = 0.01, nk: int = 25, tol: float = 1e-13
) -> ChiralityNormalizationAudit:
    """Audit signed Dirac mass, chirality flips, `[1,1,0]` zero mass, and velocity softening."""
    cell = make_honeycomb_2site()
    cfg = SolverConfig(
        k_grid_shape=(nk, nk),
        max_iterations=100,
        tol_correlator=tol,
        tol_gauge=tol,
        method="diis",
        mixing_alpha=0.6,
        skew_mode="retract_step",
    )
    st0, _ = solve_self_consistent_mean_field(
        cell, ModelParameters(K=-1.0), make_qsl_seed(cell), cfg
    )
    c3, c2 = h_mag / sqrt(3.0), h_mag / sqrt(2.0)
    p_idx, q_idx = [0, 4], [1, 2, 3, 5, 6, 7]

    def _solve_dirac(h_vec: tuple[float, float, float]) -> tuple[float, float, float]:
        params = ModelParameters(K=-1.0, h=h_vec)
        st_h, met = solve_self_consistent_mean_field(cell, params, st0, cfg)
        if not met.converged:
            raise RuntimeError(f"scMFT did not converge for h_vec={h_vec} on nk={nk}")
        hk_bloch = build_bloch_hamiltonian(K_DIRAC, cell, params, st_h)[0].numpy()
        hk_can = 4.0 * hk_bloch
        evals_can = np.linalg.eigvalsh(hk_can)
        delta_can = float(evals_can[4] - evals_can[3])
        delta_bloch = float(np.linalg.eigvalsh(hk_bloch)[4] - np.linalg.eigvalsh(hk_bloch)[3])
        s_mat = hk_can[np.ix_(p_idx, p_idx)] - hk_can[np.ix_(p_idx, q_idx)] @ np.linalg.solve(
            hk_can[np.ix_(q_idx, q_idx)], hk_can[np.ix_(q_idx, p_idx)]
        )
        m_signed = 0.5 * float((s_mat[0, 0] - s_mat[1, 1]).real)
        return m_signed, delta_can, delta_bloch

    m_pos, d_can_pos, d_bloch_pos = _solve_dirac((c3, c3, c3))
    m_neg, _, _ = _solve_dirac((-c3, -c3, -c3))
    m_11m1, _, _ = _solve_dirac((c3, c3, -c3))
    m_110, d_110_fixed_k, _ = _solve_dirac((c2, c2, 0.0))

    # Measure Dirac Fermi velocity renormalization along +[111] via small dk displacement
    dk = 1e-4
    k_pair = np.array([[1.0 / 3.0, 2.0 / 3.0], [1.0 / 3.0 + dk, 2.0 / 3.0]], dtype=np.float64)
    ev0 = np.linalg.eigvalsh(
        4.0 * build_bloch_hamiltonian(k_pair, cell, ModelParameters(K=-1.0), st0).numpy()
    )
    vf0 = float(ev0[1, 4] / dk)
    params_pos = ModelParameters(K=-1.0, h=(c3, c3, c3))
    st_pos, _ = solve_self_consistent_mean_field(cell, params_pos, st0, cfg)
    ev_h = np.linalg.eigvalsh(
        4.0 * build_bloch_hamiltonian(k_pair, cell, params_pos, st_pos).numpy()
    )
    vf_h = sqrt(max(0.0, float(ev_h[1, 4] ** 2 - ev_h[0, 4] ** 2))) / dk
    vel_coeff = ((vf_h - vf0) / vf0) / (h_mag**2)

    h3 = h_mag**3
    return ChiralityNormalizationAudit(
        h_mag=float(h_mag),
        nk=nk,
        m_signed_pos111_over_h3=m_pos / h3,
        m_signed_neg111_over_h3=m_neg / h3,
        m_signed_11m1_over_h3=m_11m1 / h3,
        m_signed_110_over_h3=m_110 / h3,
        delta_can_pos111_over_h3=d_can_pos / h3,
        delta_bloch_pos111_over_h3=d_bloch_pos / h3,
        band_sep_vs_two_mass_diff=abs(d_can_pos - 2.0 * abs(m_pos)) / h3,
        fixed_k_110_node_shift_gap=d_110_fixed_k,
        velocity_renorm_coeff_h2=vel_coeff,
        p_phys_h_lambda_p_phys_norm=verify_p_phys_h_lambda_vanishes(),
    )


def verify_hellmann_feynman_and_susceptibility_fd(
    *,
    h_grid: tuple[float, ...] = (0.002, 0.004, 0.008),
    nk: int = 25,
    tol: float = 1e-13,
) -> HellmannFeynmanChiCheck:
    """Verify `e(h) - e(0) = -1/2 chi_MF h^2` and `m(h) = chi_MF h` with Richardson FD."""
    if len(h_grid) < 2:
        raise ValueError("h_grid requires at least 2 points for Richardson extrapolation")
    cell = make_honeycomb_2site()
    cfg = SolverConfig(
        k_grid_shape=(nk, nk),
        max_iterations=100,
        tol_correlator=tol,
        tol_gauge=tol,
        method="diis",
        mixing_alpha=0.6,
        skew_mode="retract_step",
    )
    st0, _ = solve_self_consistent_mean_field(
        cell, ModelParameters(K=-1.0), make_qsl_seed(cell), cfg
    )
    e0 = compute_gaussian_energy(st0, cell, ModelParameters(K=-1.0)).per_site
    chi_e: dict[float, float] = {}
    chi_m: dict[float, float] = {}
    h_hat = np.array([1.0, 1.0, 1.0], dtype=np.float64) / sqrt(3.0)
    curr = st0
    for h in h_grid:
        c = h / sqrt(3.0)
        params = ModelParameters(K=-1.0, h=(c, c, c))
        curr, met = solve_self_consistent_mean_field(cell, params, curr, cfg)
        if not met.converged:
            raise RuntimeError(f"scMFT failed to converge at h={h}, nk={nk}")
        eh = compute_gaussian_energy(curr, cell, params).per_site
        sig, _ = compute_sublattice_magnetizations(curr, cell)
        chi_e[h] = -2.0 * (eh - e0) / (h * h)
        chi_m[h] = float(np.mean(sig @ h_hat)) / h

    # Richardson eliminate O(h^2) term from first two h points: chi(h) = chi_0 + a_2 h^2
    h1, h2 = h_grid[0], h_grid[1]
    r2 = (h2 / h1) ** 2
    chi_e_rich = (r2 * chi_e[h1] - chi_e[h2]) / (r2 - 1.0)
    chi_m_rich = (r2 * chi_m[h1] - chi_m[h2]) / (r2 - 1.0)
    chi_an = evaluate_discrete_mesh_analytic(nk, K=-1.0).chi_mf_pauli_per_site
    return HellmannFeynmanChiCheck(
        nk=nk,
        h_grid=h_grid,
        chi_analytic_per_site=chi_an,
        chi_from_energy_by_h=chi_e,
        chi_from_mag_by_h=chi_m,
        chi_energy_richardson=chi_e_rich,
        chi_mag_richardson=chi_m_rich,
        energy_vs_analytic_diff=abs(chi_e_rich - chi_an),
        mag_vs_analytic_diff=abs(chi_m_rich - chi_an),
    )


def build_issue30_error_budget(
    *,
    chi_dat_path: str | Path | None = None,
    require_canonical_chi_hash: bool = True,
    verify_chi_meta: bool = True,
    x05_slot: X05PhysicalCubicMassSlot | None = None,
) -> Issue30ErrorBudget:
    """Assemble the complete `#30` quantitative error budget across ED, auxiliary KKT & `X-05`."""
    cont = compute_auxiliary_kkt_continuum(K=-1.0)
    anchors: tuple[ExternalSusceptibilityAnchor, ...] = load_kitaev_numerics_chi_anchors(
        chi_dat_path,
        require_canonical_hash=require_canonical_chi_hash,
        verify_meta=verify_chi_meta,
    )
    prov_keys = {(a.source_mode, a.source_sha256, a.source_path) for a in anchors}
    if len(prov_keys) != 1:
        raise ValueError(f"Inconsistent susceptibility anchor provenance across rows: {prov_keys}")
    chi_source_mode, chi_source_sha256, chi_source_path = next(iter(prov_keys))
    sector_notes = {
        8: "4-vison uniform pi-flux GS (Delta_flux=-0.4561 < 0); chi = 1 + 2/sqrt(3)",
        12: "4-fold GS (1 zero-flux + 3 four-vison, Delta_flux=0); adiab selects zero-flux",
        18: "3-fold zero-flux P_ff GS (Delta_flux=+0.2169 > 0, separated 2-vison lowest Q)",
    }
    rows = tuple(
        SusceptibilityComparisonRow(
            n_sites=a.n_sites,
            nx=a.nx,
            ny=a.ny,
            g0=a.g0,
            flux_sector_note=sector_notes.get(a.n_sites, "periodic honeycomb torus"),
            ed_chi_iso_pauli=a.chi_iso_111,
            ed_chi_adiab_pauli=a.chi_adiab_111,
            ed_chi_iso_spin_half=a.chi_iso_111_spin_half,
            ed_chi_adiab_spin_half=a.chi_adiab_111_spin_half,
            mf_chi_pauli=cont.chi_mf_pauli_per_site,
            mf_chi_spin_half=cont.chi_mf_spin_half_per_site,
            ratio_ed_iso_over_mf=a.chi_iso_111 / cont.chi_mf_pauli_per_site,
            ratio_ed_adiab_over_mf=a.chi_adiab_111 / cont.chi_mf_pauli_per_site,
        )
        for a in anchors
    )
    slot = (
        x05_slot
        if x05_slot is not None
        else X05PhysicalCubicMassSlot(
            contract_id="X-05",
            source_repo="kitaev-walk-geometry",
            tracking_issue="lufreitas0000/kitaev-walk-geometry#16",
            status="blocked_on_upstream_kitaev_walk_geometry_16",
            c_phys_canonical_111=None,
            c_phys_canonical_xyz=None,
            source_git_sha=None,
            source_sha256=None,
            discrepancy_guard_note=(
                "Neither auxiliary KKT c_MF^cont=10.641799801488 (driven by unprojected KKT "
                "lambda* with P_phys H_lam P_phys=0 and flat b-dimer gap 2 E_g=2.099463 |K|) "
                "nor uncontrolled scalar-denominator t15 57.3485 h^3 may be equated to physical "
                "C_phys until SHA-256 verified full-Q resolvent exports land under X-05."
            ),
        )
    )
    return Issue30ErrorBudget(
        continuum_analytic=cont,
        susceptibility_rows=rows,
        hc01_finite_h_continuum_ref=HC01_FINITE_H_CONTINUUM_REF,
        hc01_vs_exact_h0_diff=HC01_FINITE_H_CONTINUUM_REF - cont.c_mf_canonical_111,
        phase1_legacy_fit_ref=PHASE1_LEGACY_FIT_CANONICAL_REF,
        phase1_vs_exact_rel_diff=(
            (PHASE1_LEGACY_FIT_CANONICAL_REF - cont.c_mf_canonical_111) / cont.c_mf_canonical_111
        ),
        t15_scalar_proxy_111=T15_SCALAR_CUBIC_COEFF_111,
        t15_over_mf_ratio=T15_SCALAR_CUBIC_COEFF_111 / cont.c_mf_canonical_111,
        x05_physical_slot=slot,
        chi_source_mode=chi_source_mode,
        chi_source_sha256=chi_source_sha256,
        chi_source_path=chi_source_path,
    )


__all__ = [
    "HC01_FINITE_H_CONTINUUM_REF",
    "PHASE1_LEGACY_FIT_CANONICAL_REF",
    "T15_SCALAR_CUBIC_COEFF_111",
    "T15_SCALAR_FLUX_GAP_REF",
    "AuxiliaryKKTContinuumResult",
    "ChiralityNormalizationAudit",
    "DiscreteMeshAnalyticResult",
    "HellmannFeynmanChiCheck",
    "Issue30ErrorBudget",
    "SusceptibilityComparisonRow",
    "X05PhysicalCubicMassSlot",
    "audit_normalization_and_chirality",
    "borwein_w3_one",
    "build_issue30_error_budget",
    "compute_auxiliary_kkt_continuum",
    "evaluate_discrete_mesh_analytic",
    "extrapolate_discrete_analytic_to_continuum",
    "honeycomb_dos_elliptic",
    "integrate_against_honeycomb_dos",
    "verify_hellmann_feynman_and_susceptibility_fd",
    "verify_p_phys_h_lambda_vanishes",
]
