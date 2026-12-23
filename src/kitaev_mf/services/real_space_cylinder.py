"""Generalized real-space honeycomb ladder and cylinder cluster for 4-Majorana scMFT.

Supports two explicit lattice geometries:
- ``geometry="primitive"`` (default): rectangular ``Lx x Ly`` primitive honeycomb cluster
  with ``Ly >= 2`` (``N = 2 * Lx * Ly`` sites) and independent boundary conditions
  ``bc_x, bc_y in {"pbc", "apbc", "obc"}``.
  - ``(Lx, Ly=2, bc_y="obc")``: open 2-cell oblique strip (``N = 4 * Lx`` sites, with
    ``2 * Lx`` severed transverse ``x``-bonds).
  - ``(Lx, Ly>=2, bc_y="pbc"/"apbc")``: YC-style periodic/antiperiodic cylinder.
  - ``(Lx=L, Ly=L, bc_x="pbc", bc_y="pbc")``: reduces identically to ``RealSpaceTorusCluster(L)``.
- ``geometry="regular_2leg_ladder"``: authentic Sorensen-Catuneanu-Gordon-Kee
  (arXiv:2007.07259, Sec. II Fig. 1 & Appendix D Eq. 30; matching ``kitaev-vison-dynamics``
  ``TwoLegLadderGeometry``) armchair-wrapped ``C_y = a_1 + a_2`` regular two-leg Kitaev-Gamma
  ladder with ``Ly = 1`` and ``Lx = N_rungs`` two-site rungs (``N = 2 * Lx`` sites,
  ``M = 8 * Lx`` Majoranas, 3-coordinated bulk with alternating ``x``/``y`` legs and ``z``-rungs,
  and Lieb 4-cycle pi-flux ``u_z(r) = (-1)^r`` yielding ``W_p = +1`` on Eq. 30 hexagons).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np

from kitaev_mf.domain.constants import G_MATRICES, N_MATRICES
from kitaev_mf.domain.lattice import DEFAULT_D_NN
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import EnergyBreakdown, InhomogeneousMeanFieldState
from kitaev_mf.services.fixed_point import JointAndersonSolver
from kitaev_mf.services.real_space import compute_skew_pfaffian

BoundaryCondition = Literal["pbc", "apbc", "obc"]
FluxSector = Literal["flux_free", "pi_flux"]
ClusterGeometry = Literal["primitive", "regular_2leg_ladder"]

_BOND_DISPLACEMENTS: tuple[tuple[int, int, int], ...] = (
    (0, 0, 3),  # b_idx=0: z-bond (gamma=3)
    (0, -1, 1),  # b_idx=1: x-bond (gamma=1)
    (-1, 0, 2),  # b_idx=2: y-bond (gamma=2)
)

# Armchair-wrapped C_y = a_1 + a_2 regular two-leg ladder (arXiv:2007.07259 Fig. 1):
# Directed A_r -> B_{r+dr} bonds on Ly = 1 chain of Lx = N_rungs two-site rungs.
_REGULAR_2LEG_BOND_DISPLACEMENTS: tuple[tuple[int, int, int], ...] = (
    (0, 0, 3),  # b_idx=0: z-rung A_r -> B_r (gamma=3)
    (1, 0, 1),  # b_idx=1: x-leg A_r -> B_{r+1} (gamma=1)
    (-1, 0, 2),  # b_idx=2: y-leg A_r -> B_{r-1} (gamma=2)
)


@dataclass(frozen=True)
class CylinderSolveResult:
    """Result container for inhomogeneous real-space cylinder/ladder scMFT.

    Attributes:
        state: Final inhomogeneous mean-field state ``(U, V, lambdas)``.
        omega: Real skew-symmetric Majorana covariance matrix ``Omega``.
        energy_per_site: Variational Hartree-Fock Wick internal energy per site
            ``E_MF^G / N = (E_exchange + E_field + E_multiplier) / N``, satisfying
            ``E_MF^G = E_BdG - E_exchange`` at any self-consistent fixed point.
        plaquette_fluxes: Factorized link-product Wilson loop ``W_p = prod_{b in partial p} u_b``
            on all active hexagons. Exact at the pure Kitaev limit; differs from the full Wick
            expectation by ~4-5% at moderate ``(Gamma, h)`` due to cross-bond contractions.
        converged: Whether the fixed-point residual dropped below ``tol``.
        iterations: Number of scMFT iterations performed.
        residual: Final ``max(|Delta U|, |Delta V|, |Tr(G^gamma V)|)`` residual.
        energy_breakdown: Full extensive/intensive variational Wick energy breakdown.
        bdg_energy_per_site: Quadratic BdG expectation ``<H_quad>_G / N = E_BdG / N``
            (before subtracting the scalar double-counting term ``E_exchange / N``).
        pfaffian_plaquette_fluxes: Full 12-Majorana Gaussian Wick expectation
            ``Pf(Omega|_{partial p})`` on all active hexagons, capturing cross-bond contractions
            at nonzero ``Gamma, J, h``.
    """

    state: InhomogeneousMeanFieldState
    omega: np.ndarray
    energy_per_site: float
    plaquette_fluxes: dict[tuple[int, int], float]
    converged: bool
    iterations: int
    residual: float
    energy_breakdown: EnergyBreakdown | None = None
    bdg_energy_per_site: float = 0.0
    pfaffian_plaquette_fluxes: dict[tuple[int, int], float] | None = None


@dataclass(frozen=True)
class RealSpaceCylinderCluster:
    """Generalized Lx x Ly honeycomb ladder/cylinder cluster for 4-Majorana scMFT.

    Coordinates (m1, m2) run over m1 in [0, Lx) (longitudinal x-axis / rung index) and
    m2 in [0, Ly) (transverse y-axis), with sublattice 0 (A) and 1 (B) per cell.
    Set ``geometry="regular_2leg_ladder"`` with ``Ly=1`` for the Sorensen et al.
    (arXiv:2007.07259) two-leg regular Kitaev-Gamma ladder (``N = 2 * Lx`` sites;
    all bonds have ``d2 = 0``, so ``bc_y`` is unused).
    """

    Lx: int
    Ly: int
    bc_x: BoundaryCondition = "pbc"
    bc_y: BoundaryCondition = "obc"
    d_nn: float = DEFAULT_D_NN
    geometry: ClusterGeometry = "primitive"

    def __post_init__(self) -> None:
        if self.geometry not in ("primitive", "regular_2leg_ladder"):
            raise ValueError(f"Invalid geometry: {self.geometry}")
        if self.Lx < 2:
            raise ValueError(f"Lx must be >= 2, got {self.Lx}")
        if self.geometry == "regular_2leg_ladder":
            if self.Ly != 1:
                raise ValueError(
                    f"regular_2leg_ladder requires Ly == 1 (N = 2 * Lx sites), got {self.Ly}"
                )
        elif self.Ly < 2:
            raise ValueError(f"Ly must be >= 2 to form hexagonal plaquettes, got {self.Ly}")
        if self.bc_x not in ("pbc", "apbc", "obc"):
            raise ValueError(f"Invalid bc_x: {self.bc_x}")
        if self.bc_y not in ("pbc", "apbc", "obc"):
            raise ValueError(f"Invalid bc_y: {self.bc_y}")

    @property
    def bond_displacements(self) -> tuple[tuple[int, int, int], ...]:
        """Directed A -> B bond displacement table ``(d1, d2, gamma)`` for active geometry."""
        if self.geometry == "regular_2leg_ladder":
            return _REGULAR_2LEG_BOND_DISPLACEMENTS
        return _BOND_DISPLACEMENTS

    @property
    def num_cells(self) -> int:
        """Total unit cells N_cells = Lx * Ly."""
        return self.Lx * self.Ly

    @property
    def num_sites(self) -> int:
        """Total physical lattice sites N_sites = 2 * Lx * Ly."""
        return 2 * self.num_cells

    @property
    def num_majoranas(self) -> int:
        """Total Majorana fermion modes M = 4 * N_sites = 8 * Lx * Ly."""
        return 4 * self.num_sites

    def cell_index(self, m1: int, m2: int) -> int:
        """Linear unit-cell index c = m1 + Lx * m2 for 0 <= m1 < Lx, 0 <= m2 < Ly."""
        return m1 + self.Lx * m2

    def site_index(self, m1: int, m2: int, sublattice: int) -> int:
        """Map valid cell coordinate (m1, m2) and sublattice in {0, 1} to physical site index."""
        return 2 * self.cell_index(m1, m2) + sublattice

    def majorana_slice(self, site: int) -> slice:
        """Return index slice [4*site, 4*site + 4) of the 4 Majoranas at physical site."""
        return slice(4 * site, 4 * site + 4)

    def resolve_neighbor(self, m1: int, m2: int, d1: int, d2: int) -> tuple[int, int, float] | None:
        """Resolve displaced cell (m1 + d1, m2 + d2) under (bc_x, bc_y).

        Returns:
            (t1, t2, bc_sign) where bc_sign in {+1.0, -1.0}, or None if the bond
            crosses an open boundary (OBC).
        """
        t1 = m1 + d1
        t2 = m2 + d2
        bc_sign = 1.0

        if t1 < 0 or t1 >= self.Lx:
            if self.bc_x == "obc":
                return None
            if self.bc_x == "apbc":
                bc_sign *= -1.0
            t1 %= self.Lx

        if t2 < 0 or t2 >= self.Ly:
            if self.bc_y == "obc":
                return None
            if self.bc_y == "apbc":
                bc_sign *= -1.0
            t2 %= self.Ly

        return (t1, t2, bc_sign)

    def active_plaquettes(self) -> list[tuple[int, int]]:
        """List all complete 6-site hexagonal plaquette coordinates p = (m1, m2)."""
        if self.geometry == "regular_2leg_ladder":
            if self.bc_x == "obc":
                return [(r, 0) for r in range(max(0, self.Lx - 2))]
            if self.Lx < 3:
                return []
            return [(r, 0) for r in range(self.Lx)]
        m1_range = range(1, self.Lx) if self.bc_x == "obc" else range(self.Lx)
        m2_range = range(self.Ly - 1) if self.bc_y == "obc" else range(self.Ly)
        return [(m1, m2) for m2 in m2_range for m1 in m1_range]

    def _plaquette_bonds(self, p: tuple[int, int]) -> list[tuple[int, int, int]]:
        """Return the 6 ordered perimeter bond specs ``(m1, m2, b_idx)`` for hexagon ``p``."""
        m1, m2 = p
        if self.geometry == "regular_2leg_ladder":
            if m2 != 0 or not (0 <= m1 < self.Lx):
                raise ValueError(
                    f"Plaquette {p} out of bounds for regular_2leg_ladder Lx={self.Lx}"
                )
            if (self.bc_x == "obc" and m1 + 2 >= self.Lx) or (self.bc_x != "obc" and self.Lx < 3):
                raise ValueError(
                    f"Plaquette {p} is incomplete under regular_2leg_ladder bc_x={self.bc_x!r}, "
                    f"Lx={self.Lx}"
                )
            r1 = (m1 + 1) % self.Lx
            r2 = (m1 + 2) % self.Lx
            return [
                (m1, 0, 0),
                (r1, 0, 2),
                (r1, 0, 1),
                (r2, 0, 0),
                (r2, 0, 2),
                (m1, 0, 1),
            ]
        m1_prev = (m1 - 1) % self.Lx
        m2_next = (m2 + 1) % self.Ly
        return [
            (m1, m2, 0),
            (m1, m2_next, 1),
            (m1, m2_next, 2),
            (m1_prev, m2_next, 0),
            (m1_prev, m2_next, 1),
            (m1, m2, 2),
        ]

    def make_flux_sector_seed(
        self,
        sector: FluxSector = "flux_free",
        u_amp: float = 1.0,
        c_amp: float | None = None,
        params: ModelParameters | None = None,
    ) -> InhomogeneousMeanFieldState:
        """Construct an initial InhomogeneousMeanFieldState in a specified W_p flux sector.

        For ``geometry="primitive"``, ``flux_free`` sets uniform ``u_b = +u_amp`` and ``pi_flux``
        flips every odd-column z-bond ``m1 % 2 == 1``, placing ``W_p = -1`` on every hexagon
        (requires even ``Lx`` when ``bc_x != 'obc'``).

        For ``geometry="regular_2leg_ladder"``, ``flux_free`` seeds Lieb's 4-cycle pi-flux /
        6-hexagon 0-flux ground sector (``W_p = +1`` on all Eq. 30 hexagons for OBC or even
        periodic ``Lx``) via ``u_z(r) = (-1)^r`` on z-rungs with ``u_x = u_y = +1``; ``pi_flux``
        additionally flips odd x-bonds (``b_idx == 1`` and ``r % 2 == 1``, requiring even ``Lx``
        when ``bc_x != 'obc'``) to place ``W_p = -1`` on every Eq. 30 hexagon.

        When ``c_amp`` is omitted and ``params`` is supplied, the matter-bond correlator sign is
        automatically matched to ``params.K`` (``-0.5248657`` for ferromagnetic ``K < 0``,
        ``+0.5248657`` for antiferromagnetic ``K >= 0``) so the initial seed lies in the correct
        Kitaev spin-liquid basin rather than flipping all gauge links on iteration 1.
        """
        if sector == "pi_flux" and self.bc_x != "obc" and self.Lx % 2 != 0:
            raise ValueError(
                f"Uniform pi_flux with periodic/antiperiodic bc_x requires even Lx, got Lx={self.Lx}"
            )
        U = np.zeros((self.num_cells, 3, 4, 4), dtype=np.float64)
        V = np.zeros((self.num_cells, 2, 4, 4), dtype=np.float64)
        lambdas = np.zeros((self.num_cells, 2, 3), dtype=np.float64)
        displacements = self.bond_displacements

        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                for b_idx, (d1, d2, gamma) in enumerate(displacements):
                    if self.resolve_neighbor(m1, m2, d1, d2) is None:
                        continue
                    if c_amp is not None:
                        c_val = float(c_amp)
                    elif params is not None:
                        k_bond = (
                            float(params.K[gamma - 1])
                            if isinstance(params.K, tuple)
                            else float(params.K)
                        )
                        c_val = -0.5248657 if k_bond < 0.0 else 0.5248657
                    else:
                        c_val = 0.52
                    if self.geometry == "regular_2leg_ladder":
                        u_sign = -1.0 if (b_idx == 0 and m1 % 2 == 1) else 1.0
                        if sector == "pi_flux" and b_idx == 1 and m1 % 2 == 1:
                            u_sign *= -1.0
                    else:
                        u_sign = (
                            -1.0 if (sector == "pi_flux" and b_idx == 0 and m1 % 2 == 1) else 1.0
                        )
                    U[c, b_idx, 0, 0] = c_val * u_sign
                    U[c, b_idx, gamma, gamma] = u_amp * u_sign

        return InhomogeneousMeanFieldState(U=U, V=V, lambdas=lambdas)

    def compute_gaussian_energy(
        self,
        state: InhomogeneousMeanFieldState,
        params: ModelParameters,
    ) -> EnergyBreakdown:
        """Evaluate exact inhomogeneous variational Hartree-Fock Wick energy ``E_MF^G``.

        Sums only active bonds present under ``(bc_x, bc_y)`` (excluding severed OBC bonds),
        matching ``energetics.compute_gaussian_energy`` and
        ``vison_binding_wave2c.compute_inhomogeneous_disordered_energy``:

            E_exchange = sum_{active b=<ij>} sum_{a,b'} J_b^{a,b'}
                         * (0.25 * m_i^a * m_j^{b'} - 0.5 * Tr((N^a)^T U_b N^{b'} U_b^T))
            E_field = -0.5 * sum_s sum_a h^a m_s^a
            E_multiplier = -0.25 * sum_s sum_gamma lambda_s^gamma Tr(G^gamma V_s)
            E_total = E_exchange + E_field + E_multiplier

        At any converged self-consistent fixed point (both ``T = 0`` and ``T > 0``), this obeys
        the scalar double-counting subtraction theorem ``E_total = E_BdG - E_exchange``.
        """
        if state.num_cells != self.num_cells:
            raise ValueError(
                f"State cell count {state.num_cells} does not match cluster {self.num_cells}"
            )

        moments = np.zeros((self.num_cells, 2, 3), dtype=np.float64)
        gauge_res = np.zeros((self.num_cells, 2, 3), dtype=np.float64)
        for a in (1, 2, 3):
            moments[:, :, a - 1] = np.einsum("csij,ij->cs", state.V, N_MATRICES[a])
            gauge_res[:, :, a - 1] = np.einsum("ij,csji->cs", G_MATRICES[a], state.V)

        e_exchange = 0.0
        active_bonds = 0
        displacements = self.bond_displacements
        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c_a = self.cell_index(m1, m2)
                for b_idx, (d1, d2, gamma) in enumerate(displacements):
                    resolved = self.resolve_neighbor(m1, m2, d1, d2)
                    if resolved is None:
                        continue
                    t1, t2, _bc_sign = resolved
                    c_b = self.cell_index(t1, t2)
                    active_bonds += 1
                    j_mat = params.exchange_matrix(gamma)
                    u_loc = state.U[c_a, b_idx]
                    for a in (1, 2, 3):
                        for b in (1, 2, 3):
                            j_val = float(j_mat[a - 1, b - 1])
                            if j_val == 0.0:
                                continue
                            contract = float(
                                np.sum(N_MATRICES[a] * (u_loc @ N_MATRICES[b] @ u_loc.T))
                            )
                            e_exchange += j_val * (
                                0.25 * moments[c_a, 0, a - 1] * moments[c_b, 1, b - 1]
                                - 0.5 * contract
                            )

        h_vec = params.h_vec
        e_field = -0.5 * float(np.sum(moments * h_vec[None, None, :]))
        e_multiplier = -0.25 * float(np.sum(gauge_res * state.lambdas))
        e_total = e_exchange + e_field + e_multiplier

        return EnergyBreakdown(
            E_exchange=float(e_exchange),
            E_field=float(e_field),
            E_multiplier=float(e_multiplier),
            E_total=float(e_total),
            num_bonds=active_bonds,
            num_cells=self.num_cells,
            num_sites=self.num_sites,
        )

    def assemble_skew_hamiltonian(
        self,
        params: ModelParameters,
        state: InhomogeneousMeanFieldState,
        flipped_bonds: Sequence[tuple[int, int, int]] | set[tuple[int, int, int]] | None = None,
    ) -> np.ndarray:
        """Assemble the exact real skew-symmetric M x M matrix A where H = (i/4) c^T A c."""
        if state.num_cells != self.num_cells:
            raise ValueError(
                f"State cell count {state.num_cells} does not match cluster {self.num_cells}"
            )
        flipped_set = set(flipped_bonds) if flipped_bonds is not None else set()
        A = np.zeros((self.num_majoranas, self.num_majoranas), dtype=np.float64)

        # 1. On-site Zeeman and Lagrange multiplier blocks B_s
        tr_v_n = np.zeros((self.num_sites, 3), dtype=np.float64)
        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                for sub in (0, 1):
                    s = self.site_index(m1, m2, sub)
                    v_s = state.V[c, sub]
                    for beta in (1, 2, 3):
                        tr_v_n[s, beta - 1] = float(np.trace(v_s.T @ N_MATRICES[beta]))
                    sl = self.majorana_slice(s)
                    b_s = np.zeros((4, 4), dtype=np.float64)
                    lam = state.lambdas[c, sub]
                    for gamma in (1, 2, 3):
                        if lam[gamma - 1] != 0.0:
                            b_s += lam[gamma - 1] * G_MATRICES[gamma]
                        h_val = params.h_vec[gamma - 1]
                        if h_val != 0.0:
                            b_s -= 2.0 * h_val * N_MATRICES[gamma]
                    A[sl, sl] = b_s

        # 2. Neighbor Hartree shifts and directed bond hopping blocks (respecting bc_x, bc_y)
        displacements = self.bond_displacements
        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                s_A = self.site_index(m1, m2, 0)
                sl_A = self.majorana_slice(s_A)

                for b_idx, (d1, d2, gamma) in enumerate(displacements):
                    resolved = self.resolve_neighbor(m1, m2, d1, d2)
                    if resolved is None:
                        continue
                    t1, t2, bc_sign = resolved
                    s_B = self.site_index(t1, t2, 1)
                    sl_B = self.majorana_slice(s_B)

                    j_mat = params.exchange_matrix(gamma)
                    flip_sign = -1.0 if (m1, m2, b_idx) in flipped_set else 1.0
                    u_b = state.U[c, b_idx]
                    a_b = np.zeros((4, 4), dtype=np.float64)

                    for alpha in (1, 2, 3):
                        for beta in (1, 2, 3):
                            j_ab = j_mat[alpha - 1, beta - 1]
                            if j_ab == 0.0:
                                continue
                            c_A = j_ab * tr_v_n[s_B, beta - 1]
                            if c_A != 0.0:
                                A[sl_A, sl_A] += c_A * N_MATRICES[alpha]
                            c_B = j_mat[beta - 1, alpha - 1] * tr_v_n[s_A, beta - 1]
                            if c_B != 0.0:
                                A[sl_B, sl_B] += c_B * N_MATRICES[alpha]
                            a_b += 2.0 * j_ab * (N_MATRICES[alpha] @ u_b @ N_MATRICES[beta])

                    total_sign = flip_sign * bc_sign
                    A[sl_A, sl_B] += total_sign * a_b
                    A[sl_B, sl_A] -= total_sign * a_b.T

        return np.asarray(0.5 * (A - A.T), dtype=np.float64)

    def solve_covariance(
        self,
        A: np.ndarray,
        temperature: float = 0.0,
    ) -> tuple[np.ndarray, float]:
        """Compute covariance Omega = i tanh(i A / (2 T)) (or i sgn(i A) at T=0) and BdG energy."""
        if not np.isfinite(temperature) or temperature < 0.0:
            raise ValueError(f"temperature must be finite and >= 0.0, got {temperature}")
        H_c = 1j * A.astype(np.complex128)
        w, v = np.linalg.eigh(H_c)
        if temperature > 0.0:
            occ_factor = np.tanh(w / (2.0 * temperature))
            energy = float(-0.25 * np.sum(w * occ_factor))
        else:
            occ_factor = np.sign(w)
            occ_factor[np.abs(w) < 1e-12] = 0.0
            energy = 0.5 * float(np.sum(w[w < 0]))
        omega = np.real(1j * (v @ (occ_factor[:, None] * v.conj().T)))
        omega = 0.5 * (omega - omega.T)
        return np.asarray(omega, dtype=np.float64), energy

    def extract_inhomogeneous_state(
        self,
        omega: np.ndarray,
        current_lambdas: np.ndarray | None = None,
    ) -> InhomogeneousMeanFieldState:
        """Extract local bond (U) and on-site (V) correlators, undoing APBC twist signs."""
        U_out = np.zeros((self.num_cells, 3, 4, 4), dtype=np.float64)
        displacements = self.bond_displacements
        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                s_A = self.site_index(m1, m2, 0)
                sl_A = self.majorana_slice(s_A)
                for b_idx, (d1, d2, _) in enumerate(displacements):
                    resolved = self.resolve_neighbor(m1, m2, d1, d2)
                    if resolved is None:
                        continue
                    t1, t2, bc_sign = resolved
                    s_B = self.site_index(t1, t2, 1)
                    sl_B = self.majorana_slice(s_B)
                    U_out[c, b_idx] = bc_sign * omega[sl_A, sl_B]

        V_out = np.zeros((self.num_cells, 2, 4, 4), dtype=np.float64)
        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                for sub in (0, 1):
                    s = self.site_index(m1, m2, sub)
                    sl = self.majorana_slice(s)
                    v_local = omega[sl, sl]
                    V_out[c, sub] = 0.5 * (v_local - v_local.T)

        if current_lambdas is None:
            lam_out = np.zeros((self.num_cells, 2, 3), dtype=np.float64)
        else:
            lam_out = np.asarray(current_lambdas, dtype=np.float64).copy()

        return InhomogeneousMeanFieldState(U=U_out, V=V_out, lambdas=lam_out)

    def _bond_gauge_scalar(self, omega: np.ndarray, m1: int, m2: int, b_idx: int) -> float:
        """Gauge-link expectation u_b = bc_sign * Omega_{4 s_A + gamma, 4 s_B + gamma}."""
        d1, d2, gamma = self.bond_displacements[b_idx]
        resolved = self.resolve_neighbor(m1, m2, d1, d2)
        if resolved is None:
            raise ValueError(f"Bond {(m1, m2, b_idx)} crosses an open boundary")
        t1, t2, bc_sign = resolved
        s_A = self.site_index(m1, m2, 0)
        s_B = self.site_index(t1, t2, 1)
        return float(bc_sign * omega[4 * s_A + gamma, 4 * s_B + gamma])

    def compute_plaquette_fluxes(self, omega: np.ndarray) -> dict[tuple[int, int], float]:
        """Compute factorized link-product Wilson loops W_p = prod_{b in partial p} u_b."""
        fluxes: dict[tuple[int, int], float] = {}
        for p in self.active_plaquettes():
            prod = 1.0
            for bm1, bm2, b_idx in self._plaquette_bonds(p):
                prod *= self._bond_gauge_scalar(omega, bm1, bm2, b_idx)
            fluxes[p] = prod
        return fluxes

    def compute_plaquette_pfaffian_flux(self, omega: np.ndarray, p: tuple[int, int]) -> float:
        """Compute exact 12-Majorana Pfaffian Wilson loop W_p = Pf(Omega|_{partial p}) with BC signs."""
        bond_specs = self._plaquette_bonds(p)
        displacements = self.bond_displacements
        indices: list[int] = []
        signs: list[float] = []
        for bm1, bm2, b_idx in bond_specs:
            d1, d2, gamma = displacements[b_idx]
            resolved = self.resolve_neighbor(bm1, bm2, d1, d2)
            if resolved is None:
                raise ValueError(f"Plaquette {p} is incomplete under bc=({self.bc_x}, {self.bc_y})")
            t1, t2, bc_sign = resolved
            s_A = self.site_index(bm1, bm2, 0)
            s_B = self.site_index(t1, t2, 1)
            indices.extend([4 * s_A + gamma, 4 * s_B + gamma])
            signs.extend([1.0, bc_sign])
        sub_omega = omega[np.ix_(indices, indices)]
        diag_s = np.asarray(signs, dtype=np.float64)
        twisted_sub = (diag_s[:, None] * sub_omega) * diag_s[None, :]
        return compute_skew_pfaffian(twisted_sub)

    def compute_all_plaquette_pfaffian_fluxes(
        self, omega: np.ndarray
    ) -> dict[tuple[int, int], float]:
        """Compute exact 12-Majorana Pfaffian Wilson loops Pf(Omega|_{partial p}) on all hexagons."""
        return {p: self.compute_plaquette_pfaffian_flux(omega, p) for p in self.active_plaquettes()}

    def _apply_initial_bond_flips(
        self,
        initial_state: InhomogeneousMeanFieldState,
        flipped_bonds: Sequence[tuple[int, int, int]] | set[tuple[int, int, int]] | None,
    ) -> InhomogeneousMeanFieldState:
        """Apply Z_2 branch-cut bond sign flips to a copy of the initial mean-field seed."""
        if not flipped_bonds:
            return initial_state
        u_init = initial_state.U.copy()
        displacements = self.bond_displacements
        for m1, m2, b_idx in set(flipped_bonds):
            if not (0 <= m1 < self.Lx and 0 <= m2 < self.Ly and b_idx in (0, 1, 2)):
                raise ValueError(
                    f"flipped_bonds key {(m1, m2, b_idx)} out of bounds for "
                    f"Lx={self.Lx}, Ly={self.Ly}"
                )
            d1, d2, _ = displacements[b_idx]
            if self.resolve_neighbor(m1, m2, d1, d2) is None:
                continue
            u_init[self.cell_index(m1, m2), b_idx] *= -1.0
        return InhomogeneousMeanFieldState(
            U=u_init,
            V=initial_state.V.copy(),
            lambdas=initial_state.lambdas.copy(),
        )

    def solve_inhomogeneous_scmft(
        self,
        params: ModelParameters,
        initial_state: InhomogeneousMeanFieldState,
        max_iter: int = 200,
        tol: float = 1e-8,
        accelerator: Literal["picard", "diis"] = "diis",
        mixing_alpha: float = 0.5,
        lambda_step: float = 0.25,
        diis_history_depth: int = 8,
        temperature: float = 0.0,
        flipped_bonds: Sequence[tuple[int, int, int]] | set[tuple[int, int, int]] | None = None,
    ) -> CylinderSolveResult:
        """Solve inhomogeneous 4-Majorana scMFT on the Lx x Ly strip/cylinder.

        Notes on branch cuts, convergence, and open-boundary edge modes:
        - When ``flipped_bonds`` is supplied, those active bonds are inverted in the initial
          seed ``U`` (producing the exact same first-step skew Hamiltonian ``A`` as
          ``assemble_skew_hamiltonian(..., flipped_bonds=flipped_bonds)``) and then relaxed
          self-consistently under the physical uniform-coupling Hamiltonian so that topological
          vison pairs remain trapped without distorting the exchange sign ``J_b``.
        - DIIS includes a residual-spike and step-norm safeguard that resets the Anderson history
          and falls back to a damped Picard step when an extrapolation overshoots.
        - On open-boundary strips (``bc_y='obc'`` or ``bc_x='obc'``) at nonzero Zeeman field,
          severed boundary bonds leave dangling gauge Majoranas whose KKT gauge constraint
          ``Tr(G^a V_s) = 0`` pins the edge doublet onto a zero-energy level crossing; finite
          smearing ``temperature > 0`` smoothly resolves the required fractional edge occupation
          where the strict ``T = 0`` step function ``sgn(w)`` oscillates discontinuously.
        """
        if max_iter < 1:
            raise ValueError(f"max_iter must be >= 1, got {max_iter}")
        if accelerator not in ("picard", "diis"):
            raise ValueError(f"Unknown accelerator: {accelerator!r}")
        if not np.isfinite(temperature) or temperature < 0.0:
            raise ValueError(f"temperature must be finite and >= 0.0, got {temperature}")

        state = self._apply_initial_bond_flips(initial_state, flipped_bonds)
        residual = float("inf")
        prev_residual = float("inf")
        diis_steps = 0
        omega = np.zeros((self.num_majoranas, self.num_majoranas), dtype=np.float64)
        energy_bdg = 0.0
        converged = False
        iterations = 0
        accel = (
            JointAndersonSolver(history_depth=diis_history_depth, beta=mixing_alpha)
            if accelerator == "diis"
            else None
        )
        u_size = self.num_cells * 3 * 16
        v_size = self.num_cells * 2 * 16

        def _pack(st: InhomogeneousMeanFieldState) -> np.ndarray:
            return np.concatenate([st.U.ravel(), st.V.ravel(), st.lambdas.ravel()])

        def _unpack(vec: np.ndarray) -> InhomogeneousMeanFieldState:
            u_arr = vec[:u_size].reshape((self.num_cells, 3, 4, 4))
            v_arr = vec[u_size : u_size + v_size].reshape((self.num_cells, 2, 4, 4))
            v_arr = 0.5 * (v_arr - np.swapaxes(v_arr, -1, -2))
            lam_arr = vec[u_size + v_size :].reshape((self.num_cells, 2, 3))
            return InhomogeneousMeanFieldState(U=u_arr, V=v_arr, lambdas=lam_arr)

        def _picard_step(
            curr: InhomogeneousMeanFieldState,
            nxt: InhomogeneousMeanFieldState,
            lam_t: np.ndarray,
        ) -> InhomogeneousMeanFieldState:
            u_next = (1.0 - mixing_alpha) * curr.U + mixing_alpha * nxt.U
            v_next = (1.0 - mixing_alpha) * curr.V + mixing_alpha * nxt.V
            v_next = 0.5 * (v_next - np.swapaxes(v_next, -1, -2))
            return InhomogeneousMeanFieldState(U=u_next, V=v_next, lambdas=lam_t)

        for step in range(1, max_iter + 1):
            iterations = step
            A = self.assemble_skew_hamiltonian(params, state)
            omega, energy_bdg = self.solve_covariance(A, temperature=temperature)
            new_state = self.extract_inhomogeneous_state(omega, current_lambdas=state.lambdas)

            # Gauge constraint residual: Tr(G^gamma V_s) = 0 for gamma in {1, 2, 3}
            gauge_res = np.zeros((self.num_cells, 2, 3), dtype=np.float64)
            for gamma in (1, 2, 3):
                gauge_res[:, :, gamma - 1] = np.einsum(
                    "ij,csji->cs", G_MATRICES[gamma], new_state.V
                )

            du = float(np.max(np.abs(new_state.U - state.U)))
            dv = float(np.max(np.abs(new_state.V - state.V)))
            dg = float(np.max(np.abs(gauge_res)))
            residual = max(du, dv, dg)

            lam_target = state.lambdas - lambda_step * gauge_res
            if residual < tol:
                state = InhomogeneousMeanFieldState(
                    U=new_state.U, V=new_state.V, lambdas=lam_target
                )
                converged = True
                break

            if step == max_iter:
                state = InhomogeneousMeanFieldState(
                    U=new_state.U, V=new_state.V, lambdas=lam_target
                )
                break

            if accel is not None:
                if diis_steps >= 2 and residual > 5.0 * prev_residual:
                    accel.reset()
                    diis_steps = 0
                    state = _picard_step(state, new_state, lam_target)
                else:
                    phi_state = InhomogeneousMeanFieldState(
                        U=new_state.U, V=new_state.V, lambdas=lam_target
                    )
                    x_curr = _pack(state)
                    x_phi = _pack(phi_state)
                    x_next, _ = accel.step(x_curr, x_phi)
                    pic_norm = float(np.linalg.norm(x_phi - x_curr))
                    diis_norm = float(np.linalg.norm(x_next - x_curr))
                    if not np.all(np.isfinite(x_next)) or diis_norm > 20.0 * max(pic_norm, 1e-12):
                        accel.reset()
                        diis_steps = 0
                        state = _picard_step(state, new_state, lam_target)
                    else:
                        diis_steps += 1
                        state = _unpack(x_next)
            else:
                state = _picard_step(state, new_state, lam_target)

            prev_residual = residual

        fluxes = self.compute_plaquette_fluxes(omega)
        pfaffian_fluxes = self.compute_all_plaquette_pfaffian_fluxes(omega)
        breakdown = self.compute_gaussian_energy(state, params)
        return CylinderSolveResult(
            state=state,
            omega=omega,
            energy_per_site=breakdown.per_site,
            plaquette_fluxes=fluxes,
            converged=converged,
            iterations=iterations,
            residual=residual,
            energy_breakdown=breakdown,
            bdg_energy_per_site=energy_bdg / float(self.num_sites),
            pfaffian_plaquette_fluxes=pfaffian_fluxes,
        )
