"""Track F4-02 (`kitaev-mf#12`): Finite-torus Pedrocchi parity & compressed Feshbach contracts.

Implements the repaired finite-volume foundation for exact pure-Kitaev perturbation theory:
1. Exact Pedrocchi-Chesi-Loss (2011) physical fermion-parity theorem on periodic ``L1 x L2``
   honeycomb tori across all four boundary twists ``(bc_1, bc_2) in {+1, -1}^2``, using the
   exact Clifford permutation sign ``sigma_geom = (-1)^(L1 * L2 + L1 + L2)`` (correcting legacy
   ``t12`` on odd x odd tori) and separating zero-mode physical subspace dimension
   ``2^(n_zero - 1)`` from arbitrary occupation-vector physicality (`W001-FND-03`).
2. Exhaustive small-torus flux enumeration (``L1 * L2 <= 10``), adjacent (`M0.4`) / separated
   (`M0.5`) 2-vison pair tables, and Wave-2 Gutzwiller parity-projection bridge.
3. Energy-shift covariant, fixed-label compressed ``P / Q`` Feshbach-Schur contract enforcing
   ``E in rho(Q H_0 Q | Ran Q)`` with pole-crossing rejection (`ResolventPoleError`),
   negative-semidefinite ``H_eff^(2)`` (`W001-FND-02`), and re-exported spin-ED / Zeeman
   oracles from ``exact_pt_spin_oracles.py`` (`W001-FND-05`).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from math import isfinite

import numpy as np
from numpy.typing import NDArray

from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.gutzwiller_projection import (
    _exact_spin_observables,
    assemble_torus_majorana_matrix,
    build_thouless_data,
    exact_wavefunction_from_thouless,
)
from kitaev_mf.services.gutzwiller_stability import (
    FluxSectorName,
    build_flux_sector_bonds,
    holonomy_matched_ref,
)
from test.oracles.exact_pt_spin_oracles import (
    SpinEDSusceptibilityOracle,
    build_joint_flux_free_projector,
    build_standard_spin_zeeman_operator,
    build_torus_spin_hamiltonian_and_plaquettes,
    compute_exact_spin_ed_susceptibility_oracle,
)

FOUR_TWISTS: tuple[tuple[int, int], ...] = ((1, 1), (1, -1), (-1, 1), (-1, -1))


class ResolventPoleError(ValueError):
    """Raised when external energy E collides with spec(Q H_0 Q) or violates require_below_q."""


@dataclass(frozen=True, slots=True)
class TorusParitySectorResult:
    """Pedrocchi physical-parity analysis for one `(bc_1, bc_2)` twist and flux sector."""

    nx: int
    ny: int
    bc_twist: tuple[int, int]
    n_visons: int
    prod_u: int
    sigma_geom: int
    required_matter_parity: int
    svd_det_sign: int
    n_zero_modes: int
    vacuum_is_physical: bool | None
    lowest_positive_mode: float
    e_vac: float
    e_phys: float
    e_phys_per_site: float
    gs_degeneracy: int
    singular_values: NDArray[np.float64]


@dataclass(frozen=True, slots=True)
class TorusExactPTSpectrum:
    """Exhaustive small-torus flux-sector spectrum and certified `P_ff / Q_flux` thresholds."""

    nx: int
    ny: int
    n_sites: int
    K: float
    e0_global: float
    e0_per_site: float
    g0_global: int
    first_gap: float
    e_p_ff_min: float
    e_q_flux_min: float
    delta_flux: float
    is_exhaustive_q_cert: bool
    gs_vison_counts: tuple[int, ...]
    q_min_vison_count: int
    adjacent_pair_gap: float
    separated_pair_min_gap: float | None
    zero_flux_twists: tuple[TorusParitySectorResult, ...]


@dataclass(frozen=True, slots=True)
class Wave2ParityBridgeResult:
    """Cross-check pairing Pedrocchi parity with Wave-2 Gutzwiller Thouless projection at h=0."""

    nx: int
    ny: int
    sector: FluxSectorName
    bc_twist: tuple[int, int]
    pedrocchi_e_per_site: float
    gutzwiller_e_per_site: float
    energy_diff: float
    pedrocchi_requires_1qp: bool
    gutzwiller_used_1qp: bool
    gutzwiller_plaquette_flux: float


@dataclass(frozen=True, slots=True)
class CompressedFeshbachReport:
    """Exact finite-dimensional compressed `P / Q` Feshbach-Schur contract report."""

    rank_p: int
    rank_q: int
    e_p_min: float
    e_q_min: float
    delta_flux: float
    external_energy: float
    dist_to_q_spectrum: float
    in_resolvent_set: bool
    strictly_below_q: bool
    spectral_margin: float
    resolvent_norm: float
    h_eff_1: NDArray[np.complex128] | None
    h_eff_2: NDArray[np.complex128] | None
    h_eff_2_max_eig: float | None
    h_eff_2_norm: float | None
    h_eff_3: NDArray[np.complex128] | None
    feshbach_exact_at_e: NDArray[np.complex128] | None
    neumann_ratio: float | None
    neumann_certified: bool | None


def pedrocchi_sigma_geom(nx: int, ny: int) -> int:
    """Exact Pedrocchi-Chesi-Loss geometric parity sign `(-1)^(nx * ny + nx + ny)`."""
    if nx < 2 or ny < 2:
        raise ValueError(f"Periodic torus requires nx, ny >= 2, got ({nx}, {ny})")
    return -1 if ((nx * ny + nx + ny) % 2 == 1) else 1


def verify_clifford_sigma_geom(nx: int, ny: int) -> int:
    """Verify `sigma_geom` directly by counting inversions in the 8N Majorana permutation."""
    if nx < 2 or ny < 2:
        raise ValueError(f"Periodic torus requires nx, ny >= 2, got ({nx}, {ny})")
    n_cells = nx * ny
    seq: list[int] = []
    for x in range(nx):
        for y in range(ny):
            m = x * ny + y
            mx = ((x + 1) % nx) * ny + y
            my = x * ny + ((y + 1) % ny)
            seq.extend((8 * m + 2, 8 * m + 6, 8 * m + 0, 8 * mx + 4, 8 * m + 1, 8 * my + 5))
    seq.extend(idx for m in range(n_cells) for idx in (8 * m + 3, 8 * m + 7))
    inversions = sum(1 for i, ai in enumerate(seq) for aj in seq[i + 1 :] if ai > aj)
    perm_sign = -1 if (inversions % 2 == 1) else 1
    return perm_sign * (-1 if (n_cells % 2 == 1) else 1)


def build_torus_links(
    nx: int,
    ny: int,
    *,
    bc_twist: tuple[int, int] = (1, 1),
    flipped_bonds: Sequence[tuple[int, int, str]] = (),
) -> NDArray[np.int8]:
    """Build canonical A->B link tensor `u[x, y, axis_idx]` (`0: z, 1: x, 2: y`)."""
    if nx < 2 or ny < 2:
        raise ValueError(f"Periodic torus requires nx, ny >= 2, got ({nx}, {ny})")
    if bc_twist[0] not in (-1, 1) or bc_twist[1] not in (-1, 1):
        raise ValueError(f"bc_twist entries must be in {{-1, +1}}, got {bc_twist}")
    axis_map = {"z": 0, "x": 1, "y": 2}
    u = np.ones((nx, ny, 3), dtype=np.int8)
    if bc_twist[0] == -1:
        u[nx - 1, :, 1] = -1
    if bc_twist[1] == -1:
        u[:, ny - 1, 2] = -1
    for bx, by, ax in flipped_bonds:
        if ax not in axis_map:
            raise ValueError(f"Unsupported bond axis {ax!r}; expected 'x', 'y', or 'z'")
        u[bx % nx, by % ny, axis_map[ax]] *= -1
    return u


def compute_torus_plaquette_fluxes_u(u: NDArray[np.int8]) -> NDArray[np.int8]:
    """Compute Majorana plaquette fluxes `W[x, y] in {-1, +1}` matching `torus_plaquettes` index-for-index."""
    nx, ny, n_ax = u.shape
    if n_ax != 3:
        raise ValueError(f"Expected link shape (nx, ny, 3), got {u.shape}")
    w = np.ones((nx, ny), dtype=np.int8)
    for x in range(nx):
        xm = (x - 1) % nx
        for y in range(ny):
            yp = (y + 1) % ny
            w[x, y] = int(
                u[x, y, 0] * u[x, y, 2] * u[xm, yp, 1] * u[xm, yp, 0] * u[xm, y, 2] * u[xm, y, 1]
            )
    return w


def compute_torus_wilson_loops_u(u: NDArray[np.int8]) -> tuple[int, int]:
    """Compute primitive noncontractible Wilson loops `(W_1, W_2)` along x and y cycles."""
    nx, ny, _ = u.shape
    w1 = 1
    for x in range(nx):
        w1 *= int(u[x, 0, 0] * u[(x - 1) % nx, 0, 1])
    w2 = 1
    for y in range(ny):
        w2 *= int(u[0, y, 0] * u[0, (y - 1) % ny, 2])
    return int(w1), int(w2)


def build_links_for_flux_mask(
    flux_mask: int, nx: int, ny: int, *, bc_twist: tuple[int, int] = (1, 1)
) -> NDArray[np.int8]:
    """Construct canonical link tensor `u` realizing any even-vison plaquette bitmask."""
    n_cells = nx * ny
    if flux_mask < 0 or flux_mask >= (1 << n_cells):
        raise ValueError(f"flux_mask {flux_mask} out of range for {nx}x{ny} torus")
    targets = [(x, y) for x in range(nx) for y in range(ny) if (flux_mask >> (x * ny + y)) & 1]
    if len(targets) % 2 != 0:
        raise ValueError(f"Periodic torus forbids odd vison count ({len(targets)} requested)")
    u = build_torus_links(nx, ny, bc_twist=bc_twist)
    for tx, ty in targets:
        for cx in range(tx - 1, -1, -1):
            u[cx, ty, 2] *= -1
        for cy in range(ty, 0, -1):
            u[nx - 1, cy, 1] *= -1
    return u


def build_matter_matrix_t(u: NDArray[np.int8], *, K: float = 1.0) -> NDArray[np.float64]:
    """Build `N_cell x N_cell` bipartite matter matrix `T` (`H_K = (i/2) c_A^T T c_B`)."""
    nx, ny, _ = u.shape
    t_mat = np.zeros((nx * ny, nx * ny), dtype=np.float64)
    scale = 2.0 * abs(float(K))
    for x in range(nx):
        xp = (x + 1) % nx
        for y in range(ny):
            i = x * ny + y
            t_mat[i, i] += scale * float(u[x, y, 0])
            t_mat[i, xp * ny + y] += scale * float(u[x, y, 1])
            t_mat[i, x * ny + ((y + 1) % ny)] += scale * float(u[x, y, 2])
    return t_mat


def evaluate_torus_parity_sector(
    nx: int,
    ny: int,
    u: NDArray[np.int8],
    bc_twist: tuple[int, int],
    *,
    K: float = 1.0,
    zero_tol: float = 1e-11,
) -> TorusParitySectorResult:
    """Evaluate exact Pedrocchi physical fermion parity and projected ground energy for `u`."""
    u_svd, s_vals, vt_svd = np.linalg.svd(build_matter_matrix_t(u, K=K))
    s_sorted = np.sort(np.asarray(s_vals, dtype=np.float64))
    det_uv = 1 if float(np.linalg.det(u_svd) * np.linalg.det(vt_svd)) >= 0.0 else -1
    sigma_geom = pedrocchi_sigma_geom(nx, ny)
    prod_u = int(np.prod(u, dtype=np.int64))
    req_pi = sigma_geom * prod_u
    n_visons = int(np.sum(compute_torus_plaquette_fluxes_u(u) == -1))

    e_vac = -0.5 * float(np.sum(s_sorted))
    n_zero = int(np.sum(s_sorted < zero_tol))
    pos_modes = s_sorted[s_sorted >= zero_tol]
    lowest_pos = float(pos_modes[0]) if pos_modes.size > 0 else 0.0

    vac_phys: bool | None
    if n_zero > 0:
        vac_phys, e_phys, gs_deg = None, e_vac, 1 << (n_zero - 1)
    elif det_uv == req_pi:
        vac_phys, e_phys, gs_deg = True, e_vac, 1
    else:
        vac_phys = False
        e_phys = e_vac + lowest_pos
        gs_deg = int(np.sum(np.abs(s_sorted - lowest_pos) < 1e-9))

    return TorusParitySectorResult(
        nx=nx,
        ny=ny,
        bc_twist=bc_twist,
        n_visons=n_visons,
        prod_u=prod_u,
        sigma_geom=sigma_geom,
        required_matter_parity=req_pi,
        svd_det_sign=det_uv,
        n_zero_modes=n_zero,
        vacuum_is_physical=vac_phys,
        lowest_positive_mode=lowest_pos,
        e_vac=e_vac,
        e_phys=e_phys,
        e_phys_per_site=e_phys / float(2 * nx * ny),
        gs_degeneracy=gs_deg,
        singular_values=s_sorted,
    )


def is_occupation_vector_physical(
    occupations: Sequence[int], sector: TorusParitySectorResult
) -> bool:
    """Test explicit Bogoliubov occupation vector `n in {0, 1}^N` against physical parity."""
    n_cells = sector.nx * sector.ny
    if len(occupations) != n_cells or any(n_k not in (0, 1) for n_k in occupations):
        raise ValueError(f"Expected {n_cells} binary occupations in {{0, 1}}")
    occ_parity = -1 if (sum(occupations) % 2 == 1) else 1
    return (sector.svd_det_sign * occ_parity) == sector.required_matter_parity


def evaluate_four_twist_sectors(
    nx: int,
    ny: int,
    *,
    flipped_bonds: Sequence[tuple[int, int, str]] = (),
    K: float = 1.0,
) -> tuple[TorusParitySectorResult, ...]:
    """Evaluate Pedrocchi parity across all four `(bc_1, bc_2)` boundary twists."""
    return tuple(
        evaluate_torus_parity_sector(
            nx,
            ny,
            build_torus_links(nx, ny, bc_twist=bc, flipped_bonds=flipped_bonds),
            bc,
            K=K,
        )
        for bc in FOUR_TWISTS
    )


def evaluate_vison_pair_separation_table(
    nx: int, ny: int, *, K: float = 1.0
) -> dict[tuple[int, int], float]:
    """Compute parity-projected 2-vison creation energies `E_pair(dx, dy) - E_P_ff_min`."""
    e_p_min = min(r.e_phys for r in evaluate_four_twist_sectors(nx, ny, K=K))
    table: dict[tuple[int, int], float] = {}
    for dx in range(nx):
        for dy in range(ny):
            if dx == 0 and dy == 0:
                continue
            mask = 1 | (1 << (dx * ny + dy))
            e_pair = min(
                evaluate_torus_parity_sector(
                    nx, ny, build_links_for_flux_mask(mask, nx, ny, bc_twist=bc), bc, K=K
                ).e_phys
                for bc in FOUR_TWISTS
            )
            table[(dx, dy)] = float(e_pair - e_p_min)
    return table


def adjacent_vison_pair_displacements(nx: int, ny: int) -> frozenset[tuple[int, int]]:
    """Return all nonzero plaquette displacements `(dx, dy)` reachable by flipping one shared bond."""
    adj: set[tuple[int, int]] = set()
    for bx in range(nx):
        for by in range(ny):
            for ax in ("x", "y", "z"):
                u_fl = build_torus_links(nx, ny, flipped_bonds=((bx, by, ax),))
                w_fl = compute_torus_plaquette_fluxes_u(u_fl)
                coords = [(px, py) for px, py in np.argwhere(w_fl == -1)]
                if len(coords) == 2:
                    (p1x, p1y), (p2x, p2y) = coords
                    adj.add(((int(p2x) - int(p1x)) % nx, (int(p2y) - int(p1y)) % ny))
                    adj.add(((int(p1x) - int(p2x)) % nx, (int(p1y) - int(p2y)) % ny))
    adj.discard((0, 0))
    return frozenset(adj)


def enumerate_exhaustive_torus_flux_sectors(
    nx: int, ny: int, *, K: float = 1.0, max_cells: int = 10
) -> TorusExactPTSpectrum:
    """Exhaustively enumerate all `2^(nx*ny - 1)` flux sectors x 4 twists on a small torus."""
    n_cells = nx * ny
    if n_cells > max_cells:
        raise ValueError(f"Exhaustive enumeration capped at {max_cells} cells, got {n_cells}")

    levels: list[tuple[float, int, int]] = []
    zero_flux_list: list[TorusParitySectorResult] = []
    e_p_min, e_q_min, q_min_nv = float("inf"), float("inf"), -1
    for mask in range(1 << n_cells):
        nv = mask.bit_count()
        if nv % 2 != 0:
            continue
        for bc in FOUR_TWISTS:
            res = evaluate_torus_parity_sector(
                nx, ny, build_links_for_flux_mask(mask, nx, ny, bc_twist=bc), bc, K=K
            )
            levels.append((res.e_phys, res.gs_degeneracy, nv))
            if nv == 0:
                zero_flux_list.append(res)
                e_p_min = min(e_p_min, res.e_phys)
            elif res.e_phys < e_q_min:
                e_q_min, q_min_nv = res.e_phys, nv

    levels.sort(key=lambda item: item[0])
    e0_global = levels[0][0]
    g0_global = sum(deg for e_val, deg, _ in levels if abs(e_val - e0_global) < 1e-9)
    gs_visons = tuple(sorted({nv for e_val, _, nv in levels if abs(e_val - e0_global) < 1e-9}))
    next_e = next(e_val for e_val, _, _ in levels if e_val > e0_global + 1e-9)
    pair_table = evaluate_vison_pair_separation_table(nx, ny, K=K)
    adj_disps = adjacent_vison_pair_displacements(nx, ny)
    adj_gap = min(pair_table[d] for d in adj_disps)
    sep_vals = [v for d, v in pair_table.items() if d not in adj_disps]
    sep_min_gap: float | None = min(sep_vals) if sep_vals else None

    return TorusExactPTSpectrum(
        nx=nx,
        ny=ny,
        n_sites=2 * n_cells,
        K=abs(float(K)),
        e0_global=e0_global,
        e0_per_site=e0_global / float(2 * n_cells),
        g0_global=g0_global,
        first_gap=next_e - e0_global,
        e_p_ff_min=e_p_min,
        e_q_flux_min=e_q_min,
        delta_flux=e_q_min - e_p_min,
        is_exhaustive_q_cert=True,
        gs_vison_counts=gs_visons,
        q_min_vison_count=q_min_nv,
        adjacent_pair_gap=adj_gap,
        separated_pair_min_gap=sep_min_gap,
        zero_flux_twists=tuple(zero_flux_list),
    )


def verify_wave2_gutzwiller_parity_bridge(
    nx: int, ny: int, sector: FluxSectorName, bc_twist: tuple[int, int]
) -> Wave2ParityBridgeResult:
    """Connect Wave-2 Gutzwiller 4-twist parity projection with the exact Pedrocchi selector."""
    n_sites = 2 * nx * ny
    if n_sites > 12:
        raise ValueError(f"Exact Wave-2 Thouless contraction bounded to N <= 12, got N={n_sites}")
    flipped = build_flux_sector_bonds(nx, ny, sector)
    u = build_torus_links(nx, ny, bc_twist=bc_twist, flipped_bonds=flipped)
    ped = evaluate_torus_parity_sector(nx, ny, u, bc_twist, K=1.0)
    needs_1qp = ped.vacuum_is_physical is False

    cell = make_honeycomb_2site()
    st0 = MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=-0.5248657458506312)
    a_mat = assemble_torus_majorana_matrix(
        nx, ny, ModelParameters(K=-1.0), st0, bc_twist=bc_twist, flipped_bonds=flipped
    )
    det_ref = holonomy_matched_ref(nx, ny, bc_twist, flipped)
    tdata = build_thouless_data(
        a_mat, n_sites, excite_lowest_qp=needs_1qp, candidate_refs=(det_ref,)
    )
    if tdata is None:
        raise RuntimeError(f"Thouless parity bridge failed on ({nx},{ny}) {sector} bc={bc_twist}")
    psi = exact_wavefunction_from_thouless(tdata[0], tdata[1])
    if psi is None:
        raise RuntimeError(f"Zero physical weight on ({nx},{ny}) {sector} bc={bc_twist}")
    e_gutz, _, wp_gutz, _ = _exact_spin_observables(nx, ny, 0.0, psi)
    return Wave2ParityBridgeResult(
        nx=nx,
        ny=ny,
        sector=sector,
        bc_twist=bc_twist,
        pedrocchi_e_per_site=ped.e_phys_per_site,
        gutzwiller_e_per_site=e_gutz,
        energy_diff=abs(e_gutz - ped.e_phys_per_site),
        pedrocchi_requires_1qp=needs_1qp,
        gutzwiller_used_1qp=needs_1qp,
        gutzwiller_plaquette_flux=wp_gutz,
    )


def evaluate_compressed_feshbach_contract(
    h0: NDArray[np.complex128] | NDArray[np.float64],
    p_proj: NDArray[np.complex128] | NDArray[np.float64],
    external_energy: float,
    *,
    v_pert: NDArray[np.complex128] | NDArray[np.float64] | None = None,
    pole_tol: float = 1e-10,
    require_below_q: bool = False,
) -> CompressedFeshbachReport:
    """Evaluate exact compressed `P / Q` Feshbach-Schur contract with resolvent validity check."""
    e_ext = float(external_energy)
    tol_p = float(pole_tol)
    if not isfinite(e_ext):
        raise ValueError(f"external_energy must be finite, got {external_energy!r}")
    if not isfinite(tol_p) or tol_p < 0.0:
        raise ValueError(f"pole_tol must be finite and >= 0, got {pole_tol!r}")

    h0_c = np.asarray(h0, dtype=np.complex128)
    p_c = np.asarray(p_proj, dtype=np.complex128)
    if not bool(np.all(np.isfinite(h0_c))) or not bool(np.all(np.isfinite(p_c))):
        raise ValueError("H0 and P must contain only finite entries")
    if h0_c.ndim != 2 or h0_c.shape[0] != h0_c.shape[1] or p_c.shape != h0_c.shape:
        raise ValueError(f"Mismatched matrix shapes: H0={h0_c.shape}, P={p_c.shape}")
    if float(np.max(np.abs(h0_c - h0_c.conj().T))) > 1e-10:
        raise ValueError("H0 must be self-adjoint")
    if (
        float(np.max(np.abs(p_c - p_c.conj().T))) > 1e-10
        or float(np.max(np.abs(p_c @ p_c - p_c))) > 1e-10
        or float(np.max(np.abs(p_c @ h0_c - h0_c @ p_c))) > 1e-9
    ):
        raise ValueError("P must be a commuting orthogonal projector (P=P^dag=P^2, [P, H0]=0)")

    pe, pv = np.linalg.eigh(p_c)
    vp, vq = pv[:, pe > 0.5], pv[:, pe <= 0.5]
    if vp.shape[1] == 0 or vq.shape[1] == 0:
        raise ValueError(f"Both Ran(P) and Ran(Q) must be nonempty: ({vp.shape[1]}, {vq.shape[1]})")

    h_pp = 0.5 * (vp.conj().T @ h0_c @ vp + (vp.conj().T @ h0_c @ vp).conj().T)
    h_qq = 0.5 * (vq.conj().T @ h0_c @ vq + (vq.conj().T @ h0_c @ vq).conj().T)
    ev_p = np.linalg.eigvalsh(h_pp)
    ev_q, u_q = np.linalg.eigh(h_qq)
    e_p_min, e_q_min = float(ev_p[0]), float(ev_q[0])
    dist_q = float(np.min(np.abs(ev_q - e_ext)))
    strictly_below = e_ext < e_q_min - tol_p
    if dist_q <= tol_p:
        raise ResolventPoleError(
            f"External energy E={e_ext:.10g} collides with spec(Q H_0 Q | Ran Q) (dist={dist_q:.2e})"
        )
    if require_below_q and not strictly_below:
        raise ResolventPoleError(
            f"External energy E={e_ext:.10g} >= E_Q_min={e_q_min:.10g} (margin={e_q_min - e_ext:.2e})"
        )

    r0_q = (u_q * (1.0 / (e_ext - ev_q))[None, :]) @ u_q.conj().T
    h1 = h2 = h3 = f_exact = None
    h2_max = h2_norm = neumann = None
    neumann_ok = None
    if v_pert is not None:
        v_c = np.asarray(v_pert, dtype=np.complex128)
        if not bool(np.all(np.isfinite(v_c))):
            raise ValueError("v_pert must contain only finite entries")
        if v_c.shape != h0_c.shape or float(np.max(np.abs(v_c - v_c.conj().T))) > 1e-10:
            raise ValueError("v_pert must be self-adjoint with the same shape as H0")
        v_pp, v_pq, v_qq = vp.conj().T @ v_c @ vp, vp.conj().T @ v_c @ vq, vq.conj().T @ v_c @ vq
        h1 = v_pp
        h2_raw = v_pq @ r0_q @ v_pq.conj().T
        h2 = 0.5 * (h2_raw + h2_raw.conj().T)
        h2_eigs = np.linalg.eigvalsh(h2)
        h2_max, h2_norm = float(np.max(h2_eigs)), float(np.max(np.abs(h2_eigs)))
        h3_raw = v_pq @ r0_q @ v_qq @ r0_q @ v_pq.conj().T
        h3 = 0.5 * (h3_raw + h3_raw.conj().T)
        neumann = float(np.linalg.norm(v_qq @ r0_q, ord=2))
        neumann_ok = neumann < 1.0
        pert_q = e_ext * np.eye(vq.shape[1], dtype=np.complex128) - (h_qq + v_qq)
        if float(np.min(np.abs(np.linalg.eigvalsh(0.5 * (pert_q + pert_q.conj().T))))) <= tol_p:
            raise ResolventPoleError(f"E={e_ext:.10g} collides with perturbed spec(Q (H_0 + V) Q)")
        f_raw = h_pp + v_pp + v_pq @ np.linalg.solve(pert_q, v_pq.conj().T)
        f_exact = 0.5 * (f_raw + f_raw.conj().T)

    return CompressedFeshbachReport(
        rank_p=int(vp.shape[1]),
        rank_q=int(vq.shape[1]),
        e_p_min=e_p_min,
        e_q_min=e_q_min,
        delta_flux=e_q_min - e_p_min,
        external_energy=e_ext,
        dist_to_q_spectrum=dist_q,
        in_resolvent_set=True,
        strictly_below_q=strictly_below,
        spectral_margin=e_q_min - e_ext,
        resolvent_norm=float(1.0 / dist_q),
        h_eff_1=h1,
        h_eff_2=h2,
        h_eff_2_max_eig=h2_max,
        h_eff_2_norm=h2_norm,
        h_eff_3=h3,
        feshbach_exact_at_e=f_exact,
        neumann_ratio=neumann,
        neumann_certified=neumann_ok,
    )


__all__ = [
    "FOUR_TWISTS",
    "CompressedFeshbachReport",
    "ResolventPoleError",
    "SpinEDSusceptibilityOracle",
    "TorusExactPTSpectrum",
    "TorusParitySectorResult",
    "Wave2ParityBridgeResult",
    "adjacent_vison_pair_displacements",
    "build_joint_flux_free_projector",
    "build_links_for_flux_mask",
    "build_matter_matrix_t",
    "build_standard_spin_zeeman_operator",
    "build_torus_links",
    "build_torus_spin_hamiltonian_and_plaquettes",
    "compute_exact_spin_ed_susceptibility_oracle",
    "compute_torus_plaquette_fluxes_u",
    "compute_torus_wilson_loops_u",
    "enumerate_exhaustive_torus_flux_sectors",
    "evaluate_compressed_feshbach_contract",
    "evaluate_four_twist_sectors",
    "evaluate_torus_parity_sector",
    "evaluate_vison_pair_separation_table",
    "is_occupation_vector_physical",
    "pedrocchi_sigma_geom",
    "verify_clifford_sigma_geom",
    "verify_wave2_gutzwiller_parity_bridge",
]
