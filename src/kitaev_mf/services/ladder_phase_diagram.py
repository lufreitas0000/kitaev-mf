"""Two-leg Kitaev-Gamma-[111]-field ladder scMFT phase-diagram engine (arXiv:2007.07259).

Implements Issue #55 ``(phi, h_[111])`` phase-diagram sweeps on the Sorensen-Catuneanu-Gordon-Kee
armchair-wrapped ``regular_2leg_ladder`` (``Ly = 1``, ``N = 2 * Lx`` sites) with:
1. Exact ``conventions-v3.0`` spin-1/2 <-> Pauli unit bridge: ``K_P = 0.25 * cos(phi)``,
   ``Gamma_P = 0.25 * sin(phi)``, ``h_P = 0.5 * h_spin12`` (exact ``H_spin == H_Pauli``).
2. Multi-sector competition across uniform ``flux_free`` (``W_p = +1``, Lieb 4-cycle pi-flux
   ``u_z(r) = (-1)^r``), uniform ``pi_flux`` (``W_p = -1``), and unrestricted ``inhomogeneous``
   scMFT seeds (2-vison pair, staggered modulation, ``z``-rung dimer, ``[111]``-polarized).
3. Staged DIIS -> damped DIIS -> damped Picard controls with adiabatic continuation + fresh
   sector-seed hysteresis checks.
4. Physical-vs-auxiliary observable separation (12-Majorana Pfaffian vs link-product ``W_p``,
   ``<S_j>`` via ``SO4_R`` vs KKT residual ``<G_j>``, exact polarized and field-dependent
   ``z``-rung dimer diagnostics with ``kitaev-mf#27`` ``eta = -1`` ghost-dimer flagging, and
   ``auxiliary_bdg_quasiparticle_only`` BdG gaps).

Mental Image (SC-04)
--------------------
Physical picture: Coherent QSL states stitch 6-site Eq. (30) hexagons across three rungs with
Lieb-staggered ``u_z(r) = (-1)^r`` and finite leg links (``|u_x|, |u_y| > 0.5``). Off-diagonal
``Gamma`` pulls ``z``-rungs toward decoupled 2-site dimers (``|u_x|, |u_y| -> 0``, ``|u_z| > 0.1``),
where intra-rung ``Gamma`` contractions still yield large ``W_p(Pf)`` while ``W_p(link) = 0``;
strong ``[111]`` fields melt all bond links (``U -> 0``) into the polarized state (``W_p = 1/27``,
``m_|| = 1/2``).

Falsifiable qualitative prediction: At ``phi = -0.15*pi`` (``K > 0, Gamma < 0``), unprojected
scMFT collapses into an ``eta = -1`` ghost dimer (exact 2-site Gutzwiller weight ``w = 0``,
on ``z``-rungs under PBC and ``x/y``-legs under OBC at ``h = 0``) strictly below both the exact
field-dependent 2-spin dimer bound ``E_phys_dimer(h)`` and exact ``2^(2Lx)`` spin-ED; at
``phi = +0.15*pi`` (``K > 0, Gamma > 0``) it forms a modulated 4-site square VBS above spin-ED;
and at ``phi = +0.85*pi`` (``K < 0, Gamma > 0``) the decoupled ``z``-rung dimer branch stays
physical (2-site weight ``w >= 0.5`` up to machine precision, ``E_MF >= E_phys_dimer(h)``) across
the low/intermediate-field dimer regime before modulation or high-field ``[111]`` polarization.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import Any, Literal

import numpy as np

from kitaev_mf.domain.constants import N_MATRICES, SIGMA_0, SIGMA_X, SIGMA_Y, SIGMA_Z
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.qsl_bridge import extract_site_su2_expectations
from kitaev_mf.domain.state import InhomogeneousMeanFieldState
from kitaev_mf.services.gutzwiller_diagnostics import compute_gaussian_physical_weight_pfaffian
from kitaev_mf.services.real_space_cylinder import (
    BoundaryCondition,
    CylinderSolveResult,
    RealSpaceCylinderCluster,
)

SectorName = Literal["flux_free", "pi_flux", "inhomogeneous"]
PhaseTag = Literal[
    "qsl_flux_free",
    "pi_flux_dominant",
    "polarized_111",
    "decoupled_z_dimer",
    "decoupled_leg_dimer",
    "inhomogeneous_modulated",
    "intermediate_crossover",
]

DEFAULT_AFM_PHI_OVER_PI: tuple[float, ...] = tuple(round(-0.15 + 0.025 * k, 4) for k in range(13))
DEFAULT_FM_PHI_OVER_PI: tuple[float, ...] = tuple(round(0.85 + 0.025 * k, 4) for k in range(9))
DEFAULT_H_SPIN12_GRID: tuple[float, ...] = (
    0.0,
    0.05,
    0.10,
    0.15,
    0.20,
    0.25,
    0.30,
    0.35,
    0.40,
    0.50,
)

_INV_SQRT3: float = 1.0 / math.sqrt(3.0)
_N111_MATRIX: np.ndarray = (N_MATRICES[1] + N_MATRICES[2] + N_MATRICES[3]) * _INV_SQRT3
_POLARIZED_111_WP: float = 1.0 / 27.0  # (1 / sqrt(3))^6 exact product-state hexagon expectation


@dataclass(frozen=True)
class SorensenLadderCouplings:
    """Operator-equivalent spin-1/2 (arXiv:2007.07259) and Pauli (conventions-v3.0) couplings."""

    phi_over_pi: float
    h_spin12: float
    K_spin12: float
    Gamma_spin12: float
    K_pauli: float
    Gamma_pauli: float
    h_pauli: float
    h_pauli_vec: tuple[float, float, float]

    @property
    def phi_rad(self) -> float:
        """Coupling angle ``phi`` in radians."""
        return self.phi_over_pi * math.pi

    def to_model_parameters(self) -> ModelParameters:
        """Build ``kitaev-mf`` internal Pauli-kernel ``ModelParameters``."""
        return ModelParameters(
            K=self.K_pauli, Gamma=self.Gamma_pauli, J=0.0, Gamma_prime=0.0, h=self.h_pauli_vec
        )


def sorensen_phi_h_to_couplings(
    phi_over_pi: float,
    h_spin12: float,
) -> SorensenLadderCouplings:
    """Convert Sorensen ``(phi / pi, h_[111])`` spin-1/2 couplings to exact Pauli equivalents."""
    phi_pi = float(phi_over_pi)
    h_s = float(h_spin12)
    if not math.isfinite(phi_pi):
        raise ValueError(f"phi_over_pi must be finite, got {phi_over_pi!r}")
    if not math.isfinite(h_s) or h_s < 0.0:
        raise ValueError(f"h_spin12 must be finite and >= 0.0, got {h_spin12!r}")
    phi = phi_pi * math.pi
    k_spin, gamma_spin = math.cos(phi), math.sin(phi)
    k_pauli, gamma_pauli, h_pauli = 0.25 * k_spin, 0.25 * gamma_spin, 0.5 * h_s
    h_comp = h_pauli * _INV_SQRT3
    return SorensenLadderCouplings(
        phi_over_pi=phi_pi,
        h_spin12=h_s,
        K_spin12=k_spin,
        Gamma_spin12=gamma_spin,
        K_pauli=k_pauli,
        Gamma_pauli=gamma_pauli,
        h_pauli=h_pauli,
        h_pauli_vec=(h_comp, h_comp, h_comp),
    )


def verify_conventions_v3_unit_bridge(couplings: SorensenLadderCouplings) -> dict[str, float]:
    """Return exact algebraic residuals checking ``conventions-v3.0`` spin-1/2 <-> Pauli parity."""
    h_norm = math.sqrt(sum(c * c for c in couplings.h_pauli_vec))
    return {
        "k_bridge_err": abs(couplings.K_spin12 - 4.0 * couplings.K_pauli),
        "gamma_bridge_err": abs(couplings.Gamma_spin12 - 4.0 * couplings.Gamma_pauli),
        "h_bridge_err": abs(couplings.h_spin12 - 2.0 * couplings.h_pauli),
        "h_norm_err": abs(h_norm - couplings.h_pauli),
    }


def ladder_plaquette_counts(Lx: int, bc_x: BoundaryCondition) -> tuple[int, int]:
    """Return ``(n_eq30_hexagons, n_four_site_squares)`` for ``regular_2leg_ladder``.

    Explicitly separates the 6-site Eq. (30) hexagons of arXiv:2007.07259 (``max(0, Lx - 2)``
    under OBC, ``Lx`` under periodic/antiperiodic ``Lx >= 3``) from the 4-site rung squares
    (``Lx - 1`` under OBC, ``Lx`` under periodic/antiperiodic).
    """
    if Lx < 2:
        raise ValueError(f"Lx must be >= 2, got {Lx}")
    if bc_x not in ("pbc", "apbc", "obc"):
        raise ValueError(f"Invalid bc_x: {bc_x!r}")
    if bc_x == "obc":
        return (max(0, Lx - 2), Lx - 1)
    return (Lx if Lx >= 3 else 0, Lx)


def make_regular_2leg_ladder_cluster(
    Lx: int, bc_x: BoundaryCondition = "pbc"
) -> RealSpaceCylinderCluster:
    """Build a validated ``regular_2leg_ladder`` cluster enforcing even ``Lx`` for periodic BCs."""
    if Lx < 4:
        raise ValueError(f"Regular 2-leg ladder phase sweeps require Lx >= 4, got {Lx}")
    if bc_x != "obc" and Lx % 2 != 0:
        raise ValueError(
            f"Periodic/antiperiodic regular_2leg_ladder sweeps require even Lx to avoid a "
            f"Mobius leg-swap seam under u_z(r) = (-1)^r; got Lx={Lx}, bc_x={bc_x!r}"
        )
    return RealSpaceCylinderCluster(
        Lx=Lx, Ly=1, bc_x=bc_x, bc_y="obc", geometry="regular_2leg_ladder"
    )


def exact_polarized_111_energy_per_site(
    couplings: SorensenLadderCouplings, *, Lx: int = 8, bc_x: BoundaryCondition = "pbc"
) -> float:
    """Exact energy per site of the fully ``[111]``-polarized product state on the 2-leg ladder."""
    if Lx < 2:
        raise ValueError(f"Lx must be >= 2, got {Lx}")
    if bc_x not in ("pbc", "apbc", "obc"):
        raise ValueError(f"Invalid bc_x: {bc_x!r}")
    n_bonds = 3 * Lx if bc_x != "obc" else (3 * Lx - 2)
    e_bond = (couplings.K_pauli + 2.0 * couplings.Gamma_pauli) / 3.0
    return (n_bonds * e_bond) / float(2 * Lx) - couplings.h_pauli


def exact_z_rung_dimer_energies_per_site(couplings: SorensenLadderCouplings) -> tuple[float, float]:
    """Return ``(e_physical_spin12_dimer(h), e_unprojected_h0_eta_minus1_dimer)`` per site."""
    k_p, g_p, h_p = couplings.K_pauli, couplings.Gamma_pauli, couplings.h_pauli
    e_unproj = -0.5 * (abs(k_p) + 2.0 * abs(g_p))
    if h_p == 0.0:
        return (0.5 * min(-k_p, k_p - 2.0 * abs(g_p)), e_unproj)
    h_2 = k_p * np.kron(SIGMA_Z, SIGMA_Z) + g_p * (
        np.kron(SIGMA_X, SIGMA_Y) + np.kron(SIGMA_Y, SIGMA_X)
    )
    s_111 = (SIGMA_X + SIGMA_Y + SIGMA_Z) * _INV_SQRT3
    h_2 = h_2 - h_p * (np.kron(s_111, SIGMA_0) + np.kron(SIGMA_0, s_111))
    return (0.5 * float(np.linalg.eigvalsh(h_2)[0]), e_unproj)


@dataclass(frozen=True)
class ConvergenceConfig:
    """Multi-stage DIIS / damped-DIIS / Picard convergence controls for ladder scMFT."""

    tol: float = 1e-9
    primary_max_iter: int = 400
    primary_mixing_alpha: float = 0.5
    primary_lambda_step: float = 0.25
    primary_diis_depth: int = 8
    damped_max_iter: int = 600
    damped_mixing_alpha: float = 0.25
    damped_lambda_step: float = 0.12
    damped_diis_depth: int = 6
    picard_max_iter: int = 800
    picard_mixing_alpha: float = 0.20
    picard_lambda_step: float = 0.10
    temperature: float = 0.0

    def __post_init__(self) -> None:
        if not math.isfinite(self.tol) or self.tol <= 0.0:
            raise ValueError(f"tol must be finite and > 0, got {self.tol}")
        if not math.isfinite(self.temperature) or self.temperature < 0.0:
            raise ValueError(f"temperature must be finite and >= 0, got {self.temperature}")
        if self.primary_max_iter < 1 or self.damped_max_iter < 1 or self.picard_max_iter < 1:
            raise ValueError("All max_iter values must be >= 1")


@dataclass(frozen=True)
class SectorPointResult:
    """Converged (or best-effort) scMFT observables for one sector at ``(phi, h_[111])``."""

    sector: SectorName
    seed_label: str
    energy_per_site: float
    bdg_energy_per_site: float
    double_counting_residual: float
    wp_pfaffian_mean: float
    wp_pfaffian_std: float
    wp_pfaffian_min: float
    wp_pfaffian_max: float
    wp_link_mean: float
    wp_link_std: float
    m_parallel_mean: float
    m_perp_mean: float
    m_site_std: float
    bond_u_inhomogeneity: float
    min_abs_u_bond: float
    max_abs_leg_u: float
    min_abs_rung_u: float
    max_gauge_residual: float
    bdg_gap_aux: float  # auxiliary_bdg_quasiparticle_only (X-02)
    converged: bool
    iterations: int
    residual: float
    solver_stage: str
    temperature: float
    sector_retained: bool
    dimer_min_weight: float | None = None


@dataclass(frozen=True)
class LadderPhasePoint:
    """Multi-sector comparison and phase classification at one ``(phi, h_[111])`` point."""

    couplings: SorensenLadderCouplings
    flux_free: SectorPointResult
    pi_flux: SectorPointResult
    inhomogeneous: SectorPointResult
    winner_sector: SectorName
    winner_energy_per_site: float
    delta_e_pi_minus_zero: float
    phase_tag: PhaseTag
    unprojected_dimer_ghost_flag: bool

    @property
    def winner(self) -> SectorPointResult:
        """Return the winning ``SectorPointResult``."""
        return {
            "flux_free": self.flux_free,
            "pi_flux": self.pi_flux,
            "inhomogeneous": self.inhomogeneous,
        }[self.winner_sector]


@dataclass(frozen=True)
class LadderSweepResult:
    """Completed ``(phi, h_[111])`` 2-leg ladder phase-diagram sweep with susceptibilities."""

    window_name: str
    Lx: int
    bc_x: BoundaryCondition
    temperature: float
    n_eq30_hexagons: int
    n_four_site_squares: int
    phi_over_pi_grid: tuple[float, ...]
    h_spin12_grid: tuple[float, ...]
    points: tuple[LadderPhasePoint, ...]
    chi_h_grid: dict[tuple[int, int], float | None]
    chi_phi_grid: dict[tuple[int, int], float | None]

    def point_at(self, phi_idx: int, h_idx: int) -> LadderPhasePoint:
        """Retrieve ``LadderPhasePoint`` by ``(phi_idx, h_idx)`` grid indices."""
        return self.points[phi_idx * len(self.h_spin12_grid) + h_idx]

    def convergence_summary(self) -> dict[str, Any]:
        """Summarize convergence rates, worst residuals, and phase distribution across the grid."""
        sector_conv: dict[str, int] = {"flux_free": 0, "pi_flux": 0, "inhomogeneous": 0}
        winner_counts: dict[str, int] = {"flux_free": 0, "pi_flux": 0, "inhomogeneous": 0}
        phase_counts: dict[str, int] = {}
        winner_conv = ghost_count = 0
        max_res = max_dc = max_g = 0.0
        for pt in self.points:
            winner_counts[pt.winner_sector] += 1
            winner_conv += int(pt.winner.converged)
            phase_counts[pt.phase_tag] = phase_counts.get(pt.phase_tag, 0) + 1
            ghost_count += int(pt.unprojected_dimer_ghost_flag)
            for name, res in (
                ("flux_free", pt.flux_free),
                ("pi_flux", pt.pi_flux),
                ("inhomogeneous", pt.inhomogeneous),
            ):
                if res.converged:
                    sector_conv[name] += 1
                    max_res = max(max_res, res.residual)
                    max_dc = max(max_dc, res.double_counting_residual)
                    max_g = max(max_g, res.max_gauge_residual)
        return {
            "window": self.window_name,
            "Lx": self.Lx,
            "bc_x": self.bc_x,
            "temperature": self.temperature,
            "total_points": len(self.points),
            "winner_converged": winner_conv,
            "sector_converged": sector_conv,
            "winner_counts": winner_counts,
            "phase_counts": phase_counts,
            "unprojected_dimer_ghost_points": ghost_count,
            "max_converged_residual": max_res,
            "max_double_counting_err": max_dc,
            "max_gauge_residual": max_g,
        }


def make_vison_pair_seed(
    cluster: RealSpaceCylinderCluster, params: ModelParameters
) -> InhomogeneousMeanFieldState:
    """Create a 2-vison pair seed by flipping the central ``x``-leg bond (exact at h=0, Gamma=0)."""
    base = cluster.make_flux_sector_seed("flux_free", params=params)
    u_arr = base.U.copy()
    u_arr[cluster.cell_index(cluster.Lx // 2, 0), 1] *= -1.0
    return InhomogeneousMeanFieldState(U=u_arr, V=base.V.copy(), lambdas=base.lambdas.copy())


def make_staggered_inhomogeneous_seed(
    cluster: RealSpaceCylinderCluster,
    params: ModelParameters,
    *,
    bond_mod: float = 0.18,
    spin_amp: float = 0.18,
) -> InhomogeneousMeanFieldState:
    """Create a translation- and spin-symmetry-breaking inhomogeneous seed on the ladder."""
    base = cluster.make_flux_sector_seed("flux_free", params=params)
    u_arr = base.U.copy()
    v_arr = np.zeros_like(base.V)
    for r in range(cluster.Lx):
        c = cluster.cell_index(r, 0)
        parity = 1.0 if (r % 2 == 0) else -1.0
        u_arr[c, 0] *= 1.0 + bond_mod * parity
        u_arr[c, 1] *= 1.0 - 0.5 * bond_mod * parity
        u_arr[c, 2] *= 1.0 + 0.5 * bond_mod * parity
        # Break both uniform [111] and staggered sublattice/rung symmetry
        v_a = spin_amp * (0.6 * _N111_MATRIX + 0.4 * parity * N_MATRICES[(r % 3) + 1])
        v_b = spin_amp * (0.6 * _N111_MATRIX - 0.4 * parity * N_MATRICES[((r + 1) % 3) + 1])
        v_arr[c, 0] = 0.5 * (v_a - v_a.T)
        v_arr[c, 1] = 0.5 * (v_b - v_b.T)
    return InhomogeneousMeanFieldState(U=u_arr, V=v_arr, lambdas=base.lambdas.copy())


def make_polarized_111_seed(
    cluster: RealSpaceCylinderCluster,
    *,
    spin_amp: float = 0.5,
) -> InhomogeneousMeanFieldState:
    """Create a uniform ``[111]``-polarized product-state seed (``U = 0``, ``V_s ~ N_111``)."""
    u_arr = np.zeros((cluster.num_cells, 3, 4, 4), dtype=np.float64)
    v_arr = np.zeros((cluster.num_cells, 2, 4, 4), dtype=np.float64)
    lambdas = np.zeros((cluster.num_cells, 2, 3), dtype=np.float64)
    v_pol = spin_amp * _N111_MATRIX
    v_pol = 0.5 * (v_pol - v_pol.T)
    v_arr[:, :, :, :] = v_pol[None, None, :, :]
    return InhomogeneousMeanFieldState(U=u_arr, V=v_arr, lambdas=lambdas)


def make_z_rung_dimer_seed(
    cluster: RealSpaceCylinderCluster,
    params: ModelParameters,
) -> InhomogeneousMeanFieldState:
    """Create a decoupled ``z``-rung dimer seed (``u_x = u_y = 0``, staggered ``u_z(r)``)."""
    base = cluster.make_flux_sector_seed("flux_free", params=params)
    u_arr = np.zeros_like(base.U)
    u_arr[:, 0, :, :] = base.U[:, 0, :, :]
    return InhomogeneousMeanFieldState(U=u_arr, V=base.V.copy(), lambdas=base.lambdas.copy())


def solve_with_convergence_controls(
    cluster: RealSpaceCylinderCluster,
    params: ModelParameters,
    initial_state: InhomogeneousMeanFieldState,
    config: ConvergenceConfig,
    *,
    allow_fallback: bool = True,
) -> tuple[CylinderSolveResult, str, int]:
    """Run staged DIIS -> damped DIIS -> damped Picard convergence ladder."""
    cfg = config
    stages: tuple[tuple[str, int, Literal["picard", "diis"], float, float, int], ...] = (
        (
            "diis_primary",
            cfg.primary_max_iter,
            "diis",
            cfg.primary_mixing_alpha,
            cfg.primary_lambda_step,
            cfg.primary_diis_depth,
        ),
        (
            "diis_damped",
            cfg.damped_max_iter,
            "diis",
            cfg.damped_mixing_alpha,
            cfg.damped_lambda_step,
            cfg.damped_diis_depth,
        ),
        (
            "picard_fallback",
            cfg.picard_max_iter,
            "picard",
            cfg.picard_mixing_alpha,
            cfg.picard_lambda_step,
            8,
        ),
    )
    total_iters = 0
    best: CylinderSolveResult | None = None
    for idx, (label, max_it, accel, alpha, l_step, depth) in enumerate(stages):
        st = initial_state if (best is None or best.residual >= 5e-2) else best.state
        res = cluster.solve_inhomogeneous_scmft(
            params=params,
            initial_state=st,
            max_iter=max_it,
            tol=config.tol,
            accelerator=accel,
            mixing_alpha=alpha,
            lambda_step=l_step,
            diis_history_depth=depth,
            temperature=config.temperature,
        )
        total_iters += res.iterations
        if res.converged:
            return (res, label, total_iters)
        if best is None or res.residual <= best.residual:
            best = res
        if idx == 0 and not allow_fallback:
            break
    assert best is not None
    return (best, "unconverged", total_iters)


def _summarize_sector_result(
    cluster: RealSpaceCylinderCluster,
    params: ModelParameters,
    solve_res: CylinderSolveResult,
    *,
    sector: SectorName,
    seed_label: str,
    solver_stage: str,
    total_iters: int,
    temperature: float,
) -> SectorPointResult:
    """Extract physical spin, Pfaffian/link flux, inhomogeneity, and BdG-gap diagnostics."""
    pf_dict = (
        solve_res.pfaffian_plaquette_fluxes
        if solve_res.pfaffian_plaquette_fluxes is not None
        else cluster.compute_all_plaquette_pfaffian_fluxes(solve_res.omega)
    )
    pf_vals = np.array(list(pf_dict.values()), dtype=np.float64)
    lk_vals = np.array(list(solve_res.plaquette_fluxes.values()), dtype=np.float64)

    n_111 = np.array([_INV_SQRT3, _INV_SQRT3, _INV_SQRT3], dtype=np.float64)
    spins = np.empty((cluster.num_sites, 3), dtype=np.float64)
    max_gauge = 0.0
    idx = 0
    for c in range(cluster.num_cells):
        for sub in (0, 1):
            decomp = extract_site_su2_expectations(solve_res.state.V[c, sub], basis="kitaev_mf")
            spins[idx] = decomp.spin_s
            max_gauge = max(max_gauge, float(np.max(np.abs(decomp.gauge_g))))
            idx += 1

    m_par = spins @ n_111
    m_perp_vecs = spins - m_par[:, None] * n_111[None, :]
    m_perp_norms = np.linalg.norm(m_perp_vecs, axis=1)
    m_site_std = float(np.linalg.norm(np.std(spins, axis=0)))

    # Spatial modulation (diagonal |u_b|), 4x4 rung-vs-leg magnitudes, and decoupled-dimer check
    bond_stds: list[float] = []
    all_abs_u: list[float] = []
    rung_abs_u: list[float] = []
    leg_abs_u: list[float] = []
    site_deg = np.zeros(cluster.num_sites, dtype=np.int64)
    active_dimers: list[tuple[int, int, np.ndarray]] = []
    for b_idx, (d1, d2, gamma) in enumerate(cluster.bond_displacements):
        vals_b: list[float] = []
        for r in range(cluster.Lx):
            nb = cluster.resolve_neighbor(r, 0, d1, d2)
            if nb is None:
                continue
            c_i = cluster.cell_index(r, 0)
            u_mat = solve_res.state.U[c_i, b_idx]
            val = abs(float(u_mat[gamma, gamma]))
            vals_b.append(val)
            all_abs_u.append(val)
            max_u = float(np.max(np.abs(u_mat)))
            (rung_abs_u if b_idx == 0 else leg_abs_u).append(max_u)
            if max_u > 1e-3:
                site_deg[cluster.site_index(r, 0, 0)] += 1
                site_deg[cluster.site_index(nb[0], nb[1], 1)] += 1
                active_dimers.append((c_i, cluster.cell_index(nb[0], nb[1]), u_mat))
        if vals_b:
            bond_stds.append(float(np.std(vals_b)))
    bond_u_inhom = max(bond_stds) if bond_stds else 0.0
    min_abs_u = min(all_abs_u) if all_abs_u else 0.0
    max_abs_leg_u = max(leg_abs_u) if leg_abs_u else 0.0
    min_abs_rung_u = min(rung_abs_u) if rung_abs_u else 0.0
    dimer_min_weight: float | None = None
    if (
        active_dimers
        and bool(np.all(site_deg == 1))
        and min(float(np.max(np.abs(u))) for _, _, u in active_dimers) > 0.1
    ):
        om2 = np.zeros((8, 8), dtype=np.float64)
        d_weights: list[float] = []
        for c_i, c_j, u_mat in active_dimers:
            om2[:4, :4], om2[4:, 4:] = solve_res.state.V[c_i, 0], solve_res.state.V[c_j, 1]
            om2[:4, 4:], om2[4:, :4] = u_mat, -u_mat.T
            d_weights.append(float(compute_gaussian_physical_weight_pfaffian(om2)))
        dimer_min_weight = min(d_weights)

    a_mat = cluster.assemble_skew_hamiltonian(params, solve_res.state)
    bdg_gap = 2.0 * float(np.min(np.abs(np.linalg.eigvalsh(1j * a_mat.astype(np.complex128)))))
    breakdown = solve_res.energy_breakdown or cluster.compute_gaussian_energy(
        solve_res.state, params
    )
    dc_err = abs(
        solve_res.energy_per_site
        - (solve_res.bdg_energy_per_site - breakdown.E_exchange / float(cluster.num_sites))
    )

    wp_pf_mean = float(np.mean(pf_vals)) if pf_vals.size > 0 else float("nan")
    wp_pf_std = float(np.std(pf_vals)) if pf_vals.size > 0 else float("nan")
    tol_inh = 0.10 if cluster.bc_x == "obc" else 1e-2
    common_ret = pf_vals.size > 0 and wp_pf_std <= tol_inh and max_abs_leg_u >= 1e-3
    if sector == "flux_free":
        retained = bool(common_ret and wp_pf_mean > 0.2 and bond_u_inhom <= tol_inh)
    elif sector == "pi_flux":
        retained = bool(common_ret and wp_pf_mean < -0.2)
    else:
        retained = True

    return SectorPointResult(
        sector=sector,
        seed_label=seed_label,
        energy_per_site=solve_res.energy_per_site,
        bdg_energy_per_site=solve_res.bdg_energy_per_site,
        double_counting_residual=dc_err,
        wp_pfaffian_mean=wp_pf_mean,
        wp_pfaffian_std=wp_pf_std,
        wp_pfaffian_min=float(np.min(pf_vals)) if pf_vals.size > 0 else float("nan"),
        wp_pfaffian_max=float(np.max(pf_vals)) if pf_vals.size > 0 else float("nan"),
        wp_link_mean=float(np.mean(lk_vals)) if lk_vals.size > 0 else float("nan"),
        wp_link_std=float(np.std(lk_vals)) if lk_vals.size > 0 else float("nan"),
        m_parallel_mean=float(np.mean(m_par)),
        m_perp_mean=float(np.mean(m_perp_norms)),
        m_site_std=m_site_std,
        bond_u_inhomogeneity=bond_u_inhom,
        min_abs_u_bond=min_abs_u,
        max_abs_leg_u=max_abs_leg_u,
        min_abs_rung_u=min_abs_rung_u,
        max_gauge_residual=max_gauge,
        bdg_gap_aux=bdg_gap,
        converged=solve_res.converged,
        iterations=total_iters,
        residual=solve_res.residual,
        solver_stage=solver_stage,
        temperature=temperature,
        sector_retained=retained,
        dimer_min_weight=dimer_min_weight,
    )


def _pick_better_candidate(
    candidates: Sequence[tuple[SectorPointResult, InhomogeneousMeanFieldState]],
    *,
    prefer_sector_retained: bool = False,
) -> tuple[SectorPointResult, InhomogeneousMeanFieldState]:
    """Select the lowest-energy converged candidate (falling back to lowest residual)."""
    converged = [c for c in candidates if c[0].converged]
    if converged:
        pool = converged
        if prefer_sector_retained:
            retained = [c for c in converged if c[0].sector_retained]
            if retained:
                pool = retained
        return min(pool, key=lambda c: c[0].energy_per_site)
    return min(candidates, key=lambda c: c[0].residual)


def classify_ladder_phase(
    winner: SectorPointResult,
    couplings: SorensenLadderCouplings,
    *,
    bc_x: BoundaryCondition = "pbc",
) -> tuple[PhaseTag, bool]:
    """Classify the winning scMFT branch and flag unprojected ``eta = -1`` dimer ghost risk."""
    # Decoupled 2-site dimer coverings (z-rung or x/y-leg); check exact Gutzwiller weight + bound
    is_z_dimer = winner.max_abs_leg_u < 1e-3 and winner.min_abs_rung_u > 0.1
    if is_z_dimer or winner.dimer_min_weight is not None:
        e_phys_dimer, _e_unproj = exact_z_rung_dimer_energies_per_site(couplings)
        weight_ghost = winner.dimer_min_weight is not None and winner.dimer_min_weight <= 1e-12
        energy_ghost = (
            couplings.K_pauli > 0.0
            and abs(couplings.Gamma_pauli) > 1e-12
            and winner.energy_per_site < e_phys_dimer - 1e-6
        )
        tag: PhaseTag = "decoupled_z_dimer" if is_z_dimer else "decoupled_leg_dimer"
        return (tag, bool(weight_ghost or energy_ghost))

    # Fully [111]-polarized product state: W_p = 1/27, m_parallel ~ 0.5, uniform in bulk
    site_std_tol = 1e-3 if bc_x != "obc" else 2e-2
    if (
        abs(winner.wp_pfaffian_mean - _POLARIZED_111_WP) < 0.03
        and winner.m_parallel_mean > 0.45
        and winner.m_site_std < site_std_tol
    ):
        return ("polarized_111", False)

    # Genuine spatially inhomogeneous texture (distinguish physical inhomogeneity from period-2
    # retained pi_flux gauge-link modulation at Gamma != 0 and small OBC Friedel oscillations)
    if bc_x != "obc":
        is_inhom = (
            winner.wp_pfaffian_std > 1e-2
            or winner.m_site_std > 1e-2
            or (
                not (winner.sector == "pi_flux" and winner.sector_retained)
                and winner.bond_u_inhomogeneity > 1e-2
            )
        )
    else:
        is_inhom = (
            winner.wp_pfaffian_std > 0.10
            or winner.m_site_std > 0.05
            or winner.bond_u_inhomogeneity > 0.10
        )
    if is_inhom:
        return ("inhomogeneous_modulated", False)

    if winner.wp_pfaffian_mean > 0.5 and winner.m_perp_mean < 0.05:
        return ("qsl_flux_free", False)

    if winner.wp_pfaffian_mean < -0.2:
        return ("pi_flux_dominant", False)

    return ("intermediate_crossover", False)


def evaluate_ladder_point(
    cluster: RealSpaceCylinderCluster,
    couplings: SorensenLadderCouplings,
    *,
    config: ConvergenceConfig | None = None,
    warm_states: dict[SectorName, InhomogeneousMeanFieldState] | None = None,
) -> tuple[LadderPhasePoint, dict[SectorName, InhomogeneousMeanFieldState]]:
    """Compare ``flux_free``, ``pi_flux``, and ``inhomogeneous`` scMFT at one ``(phi, h)`` point."""
    cfg = config if config is not None else ConvergenceConfig()
    params = couplings.to_model_parameters()
    next_warm: dict[SectorName, InhomogeneousMeanFieldState] = {}

    def _run_seed(
        sector: SectorName,
        label: str,
        seed: InhomogeneousMeanFieldState,
        *,
        allow_fallback: bool = True,
        max_iter_override: int | None = None,
    ) -> tuple[SectorPointResult, InhomogeneousMeanFieldState]:
        run_cfg = replace(cfg, primary_max_iter=max_iter_override) if max_iter_override else cfg
        res, stage, iters = solve_with_convergence_controls(
            cluster, params, seed, run_cfg, allow_fallback=allow_fallback
        )
        summary = _summarize_sector_result(
            cluster,
            params,
            res,
            sector=sector,
            seed_label=label,
            solver_stage=stage,
            total_iters=iters,
            temperature=cfg.temperature,
        )
        return (summary, res.state)

    inhom_cands: list[tuple[SectorPointResult, InhomogeneousMeanFieldState]] = []
    any_conv = False

    # 1-2. flux_free (W_p=+1) & pi_flux (W_p=-1): warm + both Z_2 leg holonomies (Lx=4k vs 4k+2)
    def _eval_uniform(sec: Literal["flux_free", "pi_flux"]) -> SectorPointResult:
        nonlocal any_conv
        cands: list[tuple[SectorPointResult, InhomogeneousMeanFieldState]] = []
        warm_ok = False
        if warm_states and sec in warm_states:
            w_cand = _run_seed(sec, f"{sec}_warm", warm_states[sec])
            cands.append(w_cand)
            warm_ok = w_cand[0].converged and w_cand[0].sector_retained
        fresh_seed = cluster.make_flux_sector_seed(sec, params=params)
        seeds: list[tuple[str, InhomogeneousMeanFieldState]] = [(f"{sec}_fresh", fresh_seed)]
        if cluster.bc_x != "obc":
            tw_u = fresh_seed.U.copy()
            tw_u[cluster.cell_index(cluster.Lx - 1, 0), 1] *= -1.0
            tw_u[cluster.cell_index(0, 0), 2] *= -1.0
            tw_seed = InhomogeneousMeanFieldState(
                U=tw_u, V=fresh_seed.V.copy(), lambdas=fresh_seed.lambdas.copy()
            )
            prefer_tw = (cluster.bc_x == "pbc" and cluster.Lx % 4 == 0) or (
                cluster.bc_x == "apbc" and cluster.Lx % 4 == 2
            )
            seeds.insert(0 if prefer_tw else 1, (f"{sec}_seam_twisted", tw_seed))
        for lbl, sd in seeds:
            cand = _run_seed(sec, lbl, sd, allow_fallback=not warm_ok)
            cands.append(cand)
            warm_ok = warm_ok or (cand[0].converged and cand[0].sector_retained)
        for res_c, st_c in cands:
            if res_c.converged and not res_c.sector_retained:
                esc = replace(
                    res_c,
                    sector="inhomogeneous",
                    seed_label=f"{res_c.seed_label}_escaped",
                    sector_retained=True,
                )
                inhom_cands.append((esc, st_c))
                any_conv = True
        best_r, best_st = _pick_better_candidate(cands, prefer_sector_retained=True)
        next_warm[sec] = best_st
        return best_r

    ff_res = _eval_uniform("flux_free")
    pi_res = _eval_uniform("pi_flux")

    # 3. inhomogeneous / symmetry-breaking scMFT branch (with sector-escaped uniform runs above)
    if warm_states and "inhomogeneous" in warm_states:
        iw = _run_seed("inhomogeneous", "inhom_warm", warm_states["inhomogeneous"])
        inhom_cands.append(iw)
        any_conv = any_conv or iw[0].converged
    fast_cap = min(100, cfg.primary_max_iter)
    fast_seeds: list[tuple[str, InhomogeneousMeanFieldState]] = []
    if couplings.h_spin12 > 0.0:
        fast_seeds.append(("inhom_polarized_111", make_polarized_111_seed(cluster)))
    if abs(couplings.Gamma_pauli) > 1e-12:
        fast_seeds.append(("inhom_z_rung_dimer", make_z_rung_dimer_seed(cluster, params)))
    for lbl, seed in fast_seeds:
        ic = _run_seed("inhomogeneous", lbl, seed, allow_fallback=False, max_iter_override=fast_cap)
        inhom_cands.append(ic)
        any_conv = any_conv or ic[0].converged
    for lbl, seed in (
        ("inhom_vison_pair", make_vison_pair_seed(cluster, params)),
        ("inhom_staggered", make_staggered_inhomogeneous_seed(cluster, params)),
    ):
        ic = _run_seed("inhomogeneous", lbl, seed, allow_fallback=not any_conv)
        inhom_cands.append(ic)
        any_conv = any_conv or ic[0].converged
    inhom_res, inhom_state = _pick_better_candidate(inhom_cands, prefer_sector_retained=False)
    next_warm["inhomogeneous"] = inhom_state

    # Pick overall winning sector (prefer converged & sector-retained; 1e-10 deterministic tie-break)
    ordered: list[SectorPointResult] = [ff_res, pi_res, inhom_res]
    conv_ordered = [r for r in ordered if r.converged]
    if conv_ordered:
        retained_conv = [r for r in conv_ordered if r.sector_retained]
        pool = retained_conv if retained_conv else conv_ordered
        best = pool[0]
        for cand in pool[1:]:
            if cand.energy_per_site < best.energy_per_site - 1e-10:
                best = cand
    else:
        best = min(ordered, key=lambda r: r.residual)

    phase_tag, ghost_flag = classify_ladder_phase(best, couplings, bc_x=cluster.bc_x)
    return (
        LadderPhasePoint(
            couplings=couplings,
            flux_free=ff_res,
            pi_flux=pi_res,
            inhomogeneous=inhom_res,
            winner_sector=best.sector,
            winner_energy_per_site=best.energy_per_site,
            delta_e_pi_minus_zero=pi_res.energy_per_site - ff_res.energy_per_site,
            phase_tag=phase_tag,
            unprojected_dimer_ghost_flag=ghost_flag,
        ),
        next_warm,
    )


def _second_derivative_nonuniform(
    x_prev: float, x_mid: float, x_next: float, y_prev: float, y_mid: float, y_next: float
) -> float:
    """Exact 3-point finite-difference second derivative ``d^2 y / dx^2`` on arbitrary spacing."""
    h1, h2 = x_mid - x_prev, x_next - x_mid
    if h1 <= 0.0 or h2 <= 0.0:
        raise ValueError(
            f"Grid coordinates must be strictly increasing: {x_prev}, {x_mid}, {x_next}"
        )
    return 2.0 * (y_prev / (h1 * (h1 + h2)) - y_mid / (h1 * h2) + y_next / (h2 * (h1 + h2)))


def _run_stencil_chi(
    coords: Sequence[float], pts: Sequence[LadderPhasePoint], idx: int, *, scale: float = 1.0
) -> float | None:
    """Return ``-d^2 E / dx^2`` when ``idx`` is an interior strictly increasing converged triple."""
    if not (0 < idx < len(coords) - 1) or not (coords[idx - 1] < coords[idx] < coords[idx + 1]):
        return None
    if not all(pts[k].winner.converged for k in (idx - 1, idx, idx + 1)):
        return None
    return -_second_derivative_nonuniform(
        coords[idx - 1] * scale,
        coords[idx] * scale,
        coords[idx + 1] * scale,
        pts[idx - 1].winner_energy_per_site,
        pts[idx].winner_energy_per_site,
        pts[idx + 1].winner_energy_per_site,
    )


def sweep_ladder_phase_diagram(
    *,
    window_name: str,
    phi_over_pi_grid: Sequence[float],
    h_spin12_grid: Sequence[float],
    Lx: int = 8,
    bc_x: BoundaryCondition = "pbc",
    config: ConvergenceConfig | None = None,
) -> LadderSweepResult:
    """Sweep ``(phi / pi, h_[111])`` on ``regular_2leg_ladder`` with adiabatic continuation."""
    phi_tuple = tuple(float(v) for v in phi_over_pi_grid)
    h_tuple = tuple(float(v) for v in h_spin12_grid)
    if not phi_tuple or not h_tuple:
        raise ValueError("phi_over_pi_grid and h_spin12_grid must be non-empty")

    cluster = make_regular_2leg_ladder_cluster(Lx=Lx, bc_x=bc_x)
    cfg = config if config is not None else ConvergenceConfig()
    n_hex, n_sq = ladder_plaquette_counts(Lx, bc_x)

    points: list[LadderPhasePoint] = []
    for phi_pi in phi_tuple:
        warm: dict[SectorName, InhomogeneousMeanFieldState] | None = None
        for h_s in h_tuple:
            couplings = sorensen_phi_h_to_couplings(phi_pi, h_s)
            pt, warm = evaluate_ladder_point(cluster, couplings, config=cfg, warm_states=warm)
            points.append(pt)

    n_phi, n_h = len(phi_tuple), len(h_tuple)
    chi_h: dict[tuple[int, int], float | None] = {}
    chi_phi: dict[tuple[int, int], float | None] = {}
    for i_p in range(n_phi):
        row = points[i_p * n_h : (i_p + 1) * n_h]
        for i_h in range(n_h):
            chi_h[(i_p, i_h)] = _run_stencil_chi(h_tuple, row, i_h)
            col = [points[k * n_h + i_h] for k in range(n_phi)]
            chi_phi[(i_p, i_h)] = _run_stencil_chi(phi_tuple, col, i_p, scale=math.pi)

    return LadderSweepResult(
        window_name=window_name,
        Lx=Lx,
        bc_x=bc_x,
        temperature=cfg.temperature,
        n_eq30_hexagons=n_hex,
        n_four_site_squares=n_sq,
        phi_over_pi_grid=phi_tuple,
        h_spin12_grid=h_tuple,
        points=tuple(points),
        chi_h_grid=chi_h,
        chi_phi_grid=chi_phi,
    )
