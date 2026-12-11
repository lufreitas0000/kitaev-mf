"""Generalized real-space honeycomb ladder and cylinder cluster for 4-Majorana scMFT.

Supports arbitrary rectangular dimensions (Lx, Ly) with Ly >= 2 (e.g. Ly = 2, 3, 4, ...)
and independent boundary conditions along x and y:
- bc_x in {"pbc", "apbc", "obc"} (longitudinal leg/cylinder axis)
- bc_y in {"obc", "pbc", "apbc"} (transverse rung/circumference axis)

Special cases:
- (Lx, Ly=2, bc_x="pbc"/"obc", bc_y="obc"): Two-leg Kitaev-Gamma honeycomb strip (arXiv:2007.07259).
- (Lx, Ly>=2, bc_x="pbc"/"obc", bc_y="pbc"/"apbc"): YC-style periodic/antiperiodic cylinder.
- (Lx=L, Ly=L, bc_x="pbc", bc_y="pbc"): Reduces identically to RealSpaceTorusCluster(L).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np

from kitaev_mf.domain.constants import G_MATRICES, N_MATRICES
from kitaev_mf.domain.lattice import DEFAULT_D_NN
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import InhomogeneousMeanFieldState
from kitaev_mf.services.fixed_point import JointAndersonSolver
from kitaev_mf.services.real_space import compute_skew_pfaffian

BoundaryCondition = Literal["pbc", "apbc", "obc"]
FluxSector = Literal["flux_free", "pi_flux"]

_BOND_DISPLACEMENTS: tuple[tuple[int, int, int], ...] = (
    (0, 0, 3),  # b_idx=0: z-bond (gamma=3)
    (0, -1, 1),  # b_idx=1: x-bond (gamma=1)
    (-1, 0, 2),  # b_idx=2: y-bond (gamma=2)
)


@dataclass(frozen=True)
class CylinderSolveResult:
    """Result container for inhomogeneous real-space cylinder/ladder scMFT."""

    state: InhomogeneousMeanFieldState
    omega: np.ndarray
    energy_per_site: float
    plaquette_fluxes: dict[tuple[int, int], float]
    converged: bool
    iterations: int
    residual: float


@dataclass(frozen=True)
class RealSpaceCylinderCluster:
    """Generalized Lx x Ly honeycomb ladder/cylinder cluster for 4-Majorana scMFT.

    Coordinates (m1, m2) run over m1 in [0, Lx) (longitudinal x-axis) and
    m2 in [0, Ly) (transverse y-axis), with sublattice 0 (A) and 1 (B) per cell.
    """

    Lx: int
    Ly: int
    bc_x: BoundaryCondition = "pbc"
    bc_y: BoundaryCondition = "obc"
    d_nn: float = DEFAULT_D_NN

    def __post_init__(self) -> None:
        if self.Lx < 2:
            raise ValueError(f"Lx must be >= 2, got {self.Lx}")
        if self.Ly < 2:
            raise ValueError(f"Ly must be >= 2 to form hexagonal plaquettes, got {self.Ly}")
        if self.bc_x not in ("pbc", "apbc", "obc"):
            raise ValueError(f"Invalid bc_x: {self.bc_x}")
        if self.bc_y not in ("pbc", "apbc", "obc"):
            raise ValueError(f"Invalid bc_y: {self.bc_y}")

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
        m1_range = range(1, self.Lx) if self.bc_x == "obc" else range(self.Lx)
        m2_range = range(self.Ly - 1) if self.bc_y == "obc" else range(self.Ly)
        return [(m1, m2) for m2 in m2_range for m1 in m1_range]

    def make_flux_sector_seed(
        self,
        sector: FluxSector = "flux_free",
        u_amp: float = 1.0,
        c_amp: float = 0.52,
    ) -> InhomogeneousMeanFieldState:
        """Construct an initial InhomogeneousMeanFieldState in a specified W_p flux sector.

        For ``pi_flux``, every odd column m1 % 2 == 1 flips its z-bond gauge scalar u_z -> -u_amp,
        placing W_p = -1 on every hexagonal plaquette (requires even Lx when bc_x != 'obc').
        """
        if sector == "pi_flux" and self.bc_x != "obc" and self.Lx % 2 != 0:
            raise ValueError(
                f"Uniform pi_flux with periodic/antiperiodic bc_x requires even Lx, got Lx={self.Lx}"
            )
        U = np.zeros((self.num_cells, 3, 4, 4), dtype=np.float64)
        V = np.zeros((self.num_cells, 2, 4, 4), dtype=np.float64)
        lambdas = np.zeros((self.num_cells, 2, 3), dtype=np.float64)

        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                for b_idx, (d1, d2, gamma) in enumerate(_BOND_DISPLACEMENTS):
                    if self.resolve_neighbor(m1, m2, d1, d2) is None:
                        continue
                    u_sign = -1.0 if (sector == "pi_flux" and b_idx == 0 and m1 % 2 == 1) else 1.0
                    U[c, b_idx, 0, 0] = c_amp * u_sign
                    U[c, b_idx, gamma, gamma] = u_amp * u_sign

        return InhomogeneousMeanFieldState(U=U, V=V, lambdas=lambdas)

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
        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                s_A = self.site_index(m1, m2, 0)
                sl_A = self.majorana_slice(s_A)

                for b_idx, (d1, d2, gamma) in enumerate(_BOND_DISPLACEMENTS):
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
        for m2 in range(self.Ly):
            for m1 in range(self.Lx):
                c = self.cell_index(m1, m2)
                s_A = self.site_index(m1, m2, 0)
                sl_A = self.majorana_slice(s_A)
                for b_idx, (d1, d2, _) in enumerate(_BOND_DISPLACEMENTS):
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
        d1, d2, gamma = _BOND_DISPLACEMENTS[b_idx]
        resolved = self.resolve_neighbor(m1, m2, d1, d2)
        if resolved is None:
            raise ValueError(f"Bond {(m1, m2, b_idx)} crosses an open boundary")
        t1, t2, bc_sign = resolved
        s_A = self.site_index(m1, m2, 0)
        s_B = self.site_index(t1, t2, 1)
        return float(bc_sign * omega[4 * s_A + gamma, 4 * s_B + gamma])

    def compute_plaquette_fluxes(self, omega: np.ndarray) -> dict[tuple[int, int], float]:
        """Compute Wilson loops W_p = prod_{b in partial p} u_b on all active hexagons."""
        fluxes: dict[tuple[int, int], float] = {}
        for m1, m2 in self.active_plaquettes():
            m1_prev = (m1 - 1) % self.Lx
            m2_next = (m2 + 1) % self.Ly
            ub1 = self._bond_gauge_scalar(omega, m1, m2, 0)
            ub2 = self._bond_gauge_scalar(omega, m1, m2_next, 1)
            ub3 = self._bond_gauge_scalar(omega, m1, m2_next, 2)
            ub4 = self._bond_gauge_scalar(omega, m1_prev, m2_next, 0)
            ub5 = self._bond_gauge_scalar(omega, m1_prev, m2_next, 1)
            ub6 = self._bond_gauge_scalar(omega, m1, m2, 2)
            fluxes[(m1, m2)] = ub1 * ub2 * ub3 * ub4 * ub5 * ub6
        return fluxes

    def compute_plaquette_pfaffian_flux(self, omega: np.ndarray, p: tuple[int, int]) -> float:
        """Compute exact 12-Majorana Pfaffian Wilson loop W_p = Pf(Omega|_{partial p}) with BC signs."""
        m1, m2 = p
        m1_prev = (m1 - 1) % self.Lx
        m2_next = (m2 + 1) % self.Ly
        bond_specs = [
            (m1, m2, 0),
            (m1, m2_next, 1),
            (m1, m2_next, 2),
            (m1_prev, m2_next, 0),
            (m1_prev, m2_next, 1),
            (m1, m2, 2),
        ]
        indices: list[int] = []
        signs: list[float] = []
        for bm1, bm2, b_idx in bond_specs:
            d1, d2, gamma = _BOND_DISPLACEMENTS[b_idx]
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
        """Solve inhomogeneous 4-Majorana scMFT on the Lx x Ly strip/cylinder."""
        state = initial_state
        residual = float("inf")
        omega = np.zeros((self.num_majoranas, self.num_majoranas), dtype=np.float64)
        energy = 0.0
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

        for step in range(1, max_iter + 1):
            iterations = step
            A = self.assemble_skew_hamiltonian(params, state, flipped_bonds=flipped_bonds)
            omega, energy = self.solve_covariance(A, temperature=temperature)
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

            if accel is not None:
                phi_state = InhomogeneousMeanFieldState(
                    U=new_state.U, V=new_state.V, lambdas=lam_target
                )
                x_next, _ = accel.step(_pack(state), _pack(phi_state))
                state = _unpack(x_next)
            else:
                u_next = (1.0 - mixing_alpha) * state.U + mixing_alpha * new_state.U
                v_next = (1.0 - mixing_alpha) * state.V + mixing_alpha * new_state.V
                v_next = 0.5 * (v_next - np.swapaxes(v_next, -1, -2))
                state = InhomogeneousMeanFieldState(U=u_next, V=v_next, lambdas=lam_target)

        fluxes = self.compute_plaquette_fluxes(omega)
        return CylinderSolveResult(
            state=state,
            omega=omega,
            energy_per_site=energy / float(self.num_sites),
            plaquette_fluxes=fluxes,
            converged=converged,
            iterations=iterations,
            residual=residual,
        )
