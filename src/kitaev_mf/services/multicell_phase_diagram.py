"""Track F3B-02: Multi-cell translationally invariant scMFT phase-diagram engine.

Supports systematic multi-seed KKT phase competition across:
- 2-site primitive (``primitive_2site``),
- 4-site rectangular (``rectangular_4site``),
- 8-site 2x2 supercell (``supercell_8site_2x2``),
- 6-site sqrt(3)xsqrt(3) hexagonal cell (``hexagonal_6site_sqrt3``), and
- 18-site 3x3 supercell (``supercell_18site_3x3``).

Separates physical spin-singlet VBS dimers (``det U_b = +1, w_dimer = 0.5``) from unphysical
zero-physical-weight ghost dimers (``det U_b = -1, w_dimer = 0``) that arise spontaneously in
unprojected ``eta = -1`` Majorana scMFT on the ferromagnetic Kitaev-Heisenberg sector.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import cos, pi, sin, sqrt
from typing import Literal

import numpy as np
import torch
from numpy.typing import NDArray

from kitaev_mf.domain.constants import M_MATRICES
from kitaev_mf.domain.lattice import UnitCell, make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.gutzwiller_diagnostics import compute_gaussian_physical_weight_pfaffian
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian
from kitaev_mf.services.observables import compute_sublattice_magnetizations
from kitaev_mf.services.phase_stability import (
    analyze_polarized_stability,
    build_exact_polarized_kkt_state,
    classify_magnetic_order,
    klein_sublattice_labels,
    make_magnetic_order_seed,
)
from kitaev_mf.services.solver import solve_self_consistent_mean_field

OrderClassification = Literal[
    "qsl",
    "nematic_qsl",
    "dimer_vbs_physical",
    "dimer_ghost_w0",
    "plaquette_ghost_w0",
    "kekule_bond",
    "fm",
    "neel",
    "stripy",
    "zigzag",
    "120deg",
    "noncollinear",
    "other",
]


@dataclass(frozen=True, slots=True)
class BranchSolveRecord:
    """Converged KKT-scMFT branch outcome for a single unit cell and initial seed."""

    cell_name: str
    seed_name: str
    converged: bool
    iterations: int
    energy_per_site: float
    max_gauge_residual: float
    correlator_residual: float
    order_label: OrderClassification
    mean_mag_norm: float
    bond_frob_norm: float
    bond_anisotropy: float
    dimer_physical_weight: float | None
    is_kkt_admissible: bool
    is_dimer_zero_weight: bool
    state: MeanFieldState


@dataclass(frozen=True, slots=True)
class MultiCellPointResult:
    """Multi-seed phase competition summary on a single unit cell at one parameter point."""

    cell_name: str
    branches: tuple[BranchSolveRecord, ...]
    unprojected_winner: BranchSolveRecord | None
    physical_unprojected_winner: BranchSolveRecord | None
    had_zero_weight_dimer_artifact: bool
    status: Literal["ok", "no_kkt_admissible", "only_zero_weight_ghosts"] = "ok"


def embed_2site_state_into_cell(
    state_2site: MeanFieldState,
    target_cell: UnitCell,
) -> MeanFieldState:
    """Embed a 2-site primitive ``MeanFieldState`` uniformly into any honeycomb ``UnitCell``."""
    if state_2site.V.shape[0] != 2 or state_2site.U.shape[0] != 3:
        raise ValueError(
            "state_2site must originate from primitive_2site (2 sublattices, 3 bonds)."
        )
    cell2 = make_honeycomb_2site()
    bt_to_u = {cell2.bonds[b].bond_type: state_2site.U[b] for b in range(3)}

    u_out = np.stack([bt_to_u[bond.bond_type].copy() for bond in target_cell.bonds], axis=0)
    v_out = np.stack([state_2site.V[s % 2].copy() for s in range(target_cell.num_sublattices)])
    lam_out = np.stack(
        [state_2site.lambdas[s % 2].copy() for s in range(target_cell.num_sublattices)]
    )
    return MeanFieldState(U=u_out, V=v_out, lambdas=lam_out)


def verify_multicell_folding_parity(
    state_2site: MeanFieldState,
    target_cell: UnitCell,
    params: ModelParameters,
    k_grid_shape: tuple[int, int] = (4, 4),
) -> tuple[float, float]:
    """Verify exact energy and Bloch-spectrum folding parity between 2-site and ``target_cell``."""
    cell2 = make_honeycomb_2site()
    st_target = embed_2site_state_into_cell(state_2site, target_cell)
    e2 = compute_gaussian_energy(state_2site, cell2, params).per_site
    e_t = compute_gaussian_energy(st_target, target_cell, params).per_site
    e_diff = abs(e2 - e_t)

    k_t = target_cell.make_k_grid(*k_grid_shape)
    h_t = build_bloch_hamiltonian(k_t, target_cell, params, st_target)
    evals_t = np.sort(torch.linalg.eigvalsh(h_t).numpy().ravel())

    # Pull back target k-points plus all integer reciprocal-superlattice shifts inside primitive BZ
    b1_p, b2_p = cell2.reciprocal_vectors
    b_prim = np.column_stack([b1_p, b2_p])
    a_prim = np.column_stack([cell2.a1, cell2.a2])
    a_sup = np.column_stack([target_cell.a1, target_cell.a2])
    m_int = np.rint(np.linalg.solve(a_prim, a_sup)).astype(int)
    n_fold = abs(int(round(float(np.linalg.det(m_int)))))

    # Enumerate unique folded primitive wavevector shifts q = m_int^{-T} (j1, j2) mod 1
    m_inv_t = np.linalg.inv(m_int.astype(np.float64)).T
    shifts: list[NDArray[np.float64]] = []
    bound = (
        max(
            abs(int(m_int[0, 0])) + abs(int(m_int[1, 0])),
            abs(int(m_int[0, 1])) + abs(int(m_int[1, 1])),
        )
        + 1
    )
    for j1 in range(-bound, bound + 1):
        for j2 in range(-bound, bound + 1):
            cand = (m_inv_t @ np.array([j1, j2], dtype=np.float64)) % 1.0
            cand = np.where(np.isclose(cand, 1.0, atol=1e-12), 0.0, cand)
            if all(
                float(np.linalg.norm(np.minimum(np.abs(cand - s), 1.0 - np.abs(cand - s)))) > 1e-9
                for s in shifts
            ):
                shifts.append(cand)
    if len(shifts) != n_fold:
        raise RuntimeError(
            f"Expected {n_fold} BZ folding shifts for {target_cell.name}, got {len(shifts)}"
        )

    k_cart_t = target_cell.fractional_to_cartesian_k(k_t)
    k_prim_base = np.linalg.solve(b_prim, k_cart_t.T).T
    k_prim_all = np.vstack([(k_prim_base + sh[None, :]) % 1.0 for sh in shifts])
    h_2 = build_bloch_hamiltonian(k_prim_all, cell2, params, state_2site)
    evals_2 = np.sort(torch.linalg.eigvalsh(h_2).numpy().ravel())
    spec_diff = float(np.max(np.abs(evals_t - evals_2)))
    return float(e_diff), spec_diff


def make_site_spin_seed(
    cell: UnitCell,
    spin_dirs: NDArray[np.float64],
    *,
    params: ModelParameters | None = None,
    u_background: NDArray[np.float64] | None = None,
) -> MeanFieldState:
    """Construct a product or weakly bond-hybridized spin seed with optional exact KKT lambdas."""
    arr = np.asarray(spin_dirs, dtype=np.float64)
    if arr.shape != (cell.num_sublattices, 3):
        raise ValueError(f"Expected spin_dirs shape ({cell.num_sublattices}, 3), got {arr.shape}")
    v_arr = np.zeros((cell.num_sublattices, 4, 4), dtype=np.float64)
    unit_dirs = np.zeros_like(arr)
    for s in range(cell.num_sublattices):
        n = arr[s]
        nrm = float(np.linalg.norm(n))
        if nrm > 1e-14:
            n = n / nrm
            unit_dirs[s] = n
            v_arr[s] = n[0] * M_MATRICES[1] + n[1] * M_MATRICES[2] + n[2] * M_MATRICES[3]
    u_arr = (
        np.zeros((len(cell.bonds), 4, 4), dtype=np.float64)
        if u_background is None
        else np.asarray(u_background, dtype=np.float64).copy()
    )
    lams = np.zeros((cell.num_sublattices, 3), dtype=np.float64)
    if params is not None:
        h_eff = np.tile(params.h_vec, (cell.num_sublattices, 1))
        for bond in cell.bonds:
            j_mat = params.exchange_matrix(bond.bond_type)
            h_eff[bond.sublattice_i] -= j_mat @ unit_dirs[bond.sublattice_j]
            h_eff[bond.sublattice_j] -= j_mat.T @ unit_dirs[bond.sublattice_i]
        # Only initialize exact KKT lambda = h_eff when molecular field aligns with spin (sigma . h_eff > 0);
        # anti-aligned seeds are unstable maxima where nonzero lambda drives unphysical D_i = -1 runaway.
        if all(float(np.dot(unit_dirs[s], h_eff[s])) > 1e-12 for s in range(cell.num_sublattices)):
            lams = h_eff
    return MeanFieldState(U=u_arr, V=v_arr, lambdas=lams)


def make_tilted_zigzag_or_stripy_seed(
    cell: UnitCell,
    order: Literal["zigzag", "stripy"],
    *,
    params: ModelParameters | None = None,
    tilt_angle: float = 0.55,
    inplane_sign: float = 1.0,
) -> MeanFieldState:
    """Build a-c-plane tilted Zigzag or Stripy seed breaking cubic-axis saddles when Gamma != 0."""
    labels, _ = klein_sublattice_labels(cell)
    n_base = np.array(
        [
            inplane_sign * sin(tilt_angle) / sqrt(2.0),
            inplane_sign * sin(tilt_angle) / sqrt(2.0),
            cos(tilt_angle),
        ],
        dtype=np.float64,
    )
    dirs = np.zeros((cell.num_sublattices, 3), dtype=np.float64)
    for s in range(cell.num_sublattices):
        is_b = (s % 2) == 1
        # z-axis Klein sign flips between (I, Z) -> +1 and (X, Y) -> -1
        k_sgn = 1.0 if labels[s] in ("I", "Z") else -1.0
        sgn = k_sgn * (-1.0 if is_b else 1.0) if order == "zigzag" else k_sgn
        dirs[s] = sgn * n_base
    return make_site_spin_seed(cell, dirs, params=params)


def _sqrt3_coset_indices(cell: UnitCell) -> tuple[int, ...]:
    """Return coset index c in {0, 1, 2} for each sublattice of 6-site sqrt(3) or 3x3 supercell."""
    if cell.name == "hexagonal_6site_sqrt3" and cell.num_sublattices == 6:
        return (0, 0, 1, 1, 2, 2)
    if cell.name == "supercell_18site_3x3" and cell.num_sublattices == 18:
        out: list[int] = []
        for m2 in range(3):
            for m1 in range(3):
                c = (m1 - m2) % 3
                out.extend([c, c])
        return tuple(out)
    raise ValueError(
        f"120-deg/Kekule coset seed requires 6-site sqrt(3) or 3x3 cell, got {cell.name!r}"
    )


def make_120deg_seed(
    cell: UnitCell,
    *,
    params: ModelParameters | None = None,
    staggered_ab: bool = False,
    cant_111: float = 0.0,
) -> MeanFieldState:
    """Build coplanar 120-degree spin seed in the (111) plane on 6-site sqrt(3) or 3x3 cells."""
    cosets = _sqrt3_coset_indices(cell)
    e1 = np.array([1.0, -1.0, 0.0], dtype=np.float64) / sqrt(2.0)
    e2 = np.array([1.0, 1.0, -2.0], dtype=np.float64) / sqrt(6.0)
    e3 = np.array([1.0, 1.0, 1.0], dtype=np.float64) / sqrt(3.0)

    dirs = np.zeros((cell.num_sublattices, 3), dtype=np.float64)
    for s in range(cell.num_sublattices):
        theta = (2.0 * pi * float(cosets[s])) / 3.0
        n = cos(theta) * e1 + sin(theta) * e2 + cant_111 * e3
        if staggered_ab and (s % 2 == 1):
            n = -n
        dirs[s] = n / float(np.linalg.norm(n))
    return make_site_spin_seed(cell, dirs, params=params)


def make_kekule_bond_seed(
    cell: UnitCell,
    *,
    pattern: Literal["o", "y", "nematic_z"] = "o",
    delta: float = 0.30,
    u_matter: float = -0.52,
) -> MeanFieldState:
    """Build C3-preserving Kekule-O/Y or C3-breaking bond-nematic QSL seed on 6-site / 3x3."""
    base = MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=u_matter)
    u_mod = base.U.copy()
    if pattern == "o":
        # True C3-preserving Kekule-O: strengthen the 6 perimeter bonds of one hexagon plaquette
        # (2 strong + 1 weak per bond type on hexagonal_6site_sqrt3; periodic ring tiling on 3x3).
        if cell.name == "hexagonal_6site_sqrt3" and len(cell.plaquettes) >= 1:
            ring_bonds = set(cell.plaquettes[0].bond_indices)
        else:
            # Select 1/3 of plaquettes forming the Kekule-O superlattice on 3x3 (m1 - m2 == 0 mod 3)
            ring_bonds = set()
            for p_idx, plaq in enumerate(cell.plaquettes):
                m2, m1 = divmod(p_idx, 3)
                if (m1 - m2) % 3 == 0:
                    ring_bonds.update(plaq.bond_indices)
        for b_idx, bond in enumerate(cell.bonds):
            scale = 1.0 + delta if b_idx in ring_bonds else 1.0 - delta
            u_mod[b_idx, 0, 0] *= scale
            u_mod[b_idx, bond.bond_type, bond.bond_type] *= min(1.0, scale)
    elif pattern == "y":
        # True C3-preserving Kekule-Y: strengthen all 3 bonds radiating from coset-0 A vertices.
        cosets = _sqrt3_coset_indices(cell)
        for b_idx, bond in enumerate(cell.bonds):
            scale = 1.0 + delta if cosets[bond.sublattice_i] == 0 else 1.0 - 0.5 * delta
            u_mod[b_idx, 0, 0] *= scale
            u_mod[b_idx, bond.bond_type, bond.bond_type] *= min(1.0, scale)
    else:
        # C3-breaking uniform bond-nematic QSL (z-bonds vs x,y-bonds).
        for b_idx, bond in enumerate(cell.bonds):
            scale = 1.0 + delta if bond.bond_type == 3 else 1.0 - 0.5 * delta
            u_mod[b_idx, 0, 0] *= scale
            u_mod[b_idx, bond.bond_type, bond.bond_type] *= min(1.0, scale)
    return MeanFieldState(U=u_mod, V=base.V.copy(), lambdas=base.lambdas.copy())


def _is_klein_compatible(cell: UnitCell) -> bool:
    if cell.name == "rectangular_4site" and cell.num_sublattices == 4:
        return True
    if cell.name.startswith("supercell_") and "x" in cell.name:
        n1, n2 = (int(x) for x in cell.name.split("_")[-1].split("x"))
        return n1 % 2 == 0 and n2 % 2 == 0
    return False


def make_multicell_seed_suite(
    cell: UnitCell,
    params: ModelParameters,
    *,
    include_extended_seeds: bool = True,
) -> dict[str, MeanFieldState]:
    """Build deterministic multi-basin seed dictionary tailored to ``cell`` and ``params``."""
    seeds: dict[str, MeanFieldState] = {
        "qsl_fm": MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=-0.5248645),
        "qsl_afm": MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=+0.5248645),
    }

    # Polarized / FM seeds with exact local KKT multipliers
    z_vec = np.tile(np.array([0.0, 0.0, 1.0], dtype=np.float64), (cell.num_sublattices, 1))
    d111 = np.tile(
        np.array([1.0, 1.0, 1.0], dtype=np.float64) / sqrt(3.0), (cell.num_sublattices, 1)
    )
    seeds["fm_z"] = make_site_spin_seed(cell, z_vec, params=params)
    seeds["fm_111"] = make_site_spin_seed(cell, d111, params=params)
    if (
        float(np.linalg.norm(params.h_vec)) > 1e-12
        or analyze_polarized_stability(params).is_gauge_stable
    ):
        pol_st, _ = build_exact_polarized_kkt_state(cell, params)
        seeds["fm_kkt"] = pol_st

    # Neel seeds (cubic z and [111])
    ab_sign = np.array(
        [1.0 if s % 2 == 0 else -1.0 for s in range(cell.num_sublattices)], dtype=np.float64
    )
    seeds["neel_z"] = make_site_spin_seed(cell, ab_sign[:, None] * z_vec, params=params)
    seeds["neel_111"] = make_site_spin_seed(cell, ab_sign[:, None] * d111, params=params)

    has_offdiag = (
        float(np.max(np.abs(np.asarray(params.Gamma, dtype=np.float64)))) > 1e-12
        or float(np.max(np.abs(np.asarray(params.Gamma_prime, dtype=np.float64)))) > 1e-12
    )

    if _is_klein_compatible(cell):
        st_raw = make_magnetic_order_seed(cell, "stripy", axis="z")
        zz_raw = make_magnetic_order_seed(cell, "zigzag", axis="z")
        st_dirs, _ = compute_sublattice_magnetizations(st_raw, cell)
        zz_dirs, _ = compute_sublattice_magnetizations(zz_raw, cell)
        seeds["stripy_z"] = make_site_spin_seed(cell, st_dirs, params=params)
        seeds["zigzag_z"] = make_site_spin_seed(cell, zz_dirs, params=params)
        if has_offdiag and include_extended_seeds:
            seeds["zigzag_ac_pos"] = make_tilted_zigzag_or_stripy_seed(
                cell, "zigzag", params=params, tilt_angle=0.55, inplane_sign=+1.0
            )
            seeds["zigzag_ac_neg"] = make_tilted_zigzag_or_stripy_seed(
                cell, "zigzag", params=params, tilt_angle=0.55, inplane_sign=-1.0
            )
            seeds["stripy_ac"] = make_tilted_zigzag_or_stripy_seed(
                cell, "stripy", params=params, tilt_angle=0.55, inplane_sign=+1.0
            )

    if cell.name in ("hexagonal_6site_sqrt3", "supercell_18site_3x3"):
        seeds["120deg_fm"] = make_120deg_seed(cell, params=params, staggered_ab=False)
        seeds["120deg_afm"] = make_120deg_seed(cell, params=params, staggered_ab=True)
        seeds["kekule_o_fm"] = make_kekule_bond_seed(cell, pattern="o", delta=0.30, u_matter=-0.52)
        seeds["kekule_y_fm"] = make_kekule_bond_seed(cell, pattern="y", delta=0.30, u_matter=-0.52)
        seeds["nematic_z_fm"] = make_kekule_bond_seed(
            cell, pattern="nematic_z", delta=0.30, u_matter=-0.52
        )
        if include_extended_seeds and has_offdiag:
            seeds["120deg_cant"] = make_120deg_seed(
                cell, params=params, staggered_ab=True, cant_111=0.25
            )

    return seeds


def _within_bond_type_anisotropy(
    bond_norms: NDArray[np.float64],
    cell: UnitCell,
) -> float:
    """Measure translation-breaking bond spread *within* identical bond types (x, y, z)."""
    spreads: list[float] = []
    for bt in (1, 2, 3):
        vals = [float(bond_norms[i]) for i, b in enumerate(cell.bonds) if b.bond_type == bt]
        if len(vals) >= 2:
            m = float(np.mean(vals))
            if m > 1e-8:
                spreads.append((max(vals) - min(vals)) / m)
    return max(spreads, default=0.0)


def _decoupled_6site_plaquette_weight(
    state: MeanFieldState,
    cell: UnitCell,
    params: ModelParameters,
    bond_norms: NDArray[np.float64],
) -> float | None:
    """Compute exact 6-site Gutzwiller weight w = <Phi|P_G|Phi> for a decoupled Kekule-O hexagon."""
    adj: dict[int, list[int]] = {s: [] for s in range(cell.num_sublattices)}
    for b_idx, bond in enumerate(cell.bonds):
        if bond_norms[b_idx] > 0.5:
            adj[bond.sublattice_i].append(bond.sublattice_j)
            adj[bond.sublattice_j].append(bond.sublattice_i)
    if any(len(nbrs) != 2 for nbrs in adj.values()):
        return None
    # BFS one 6-site connected ring component
    comp: list[int] = [0]
    seen = {0}
    idx = 0
    while idx < len(comp):
        cur = comp[idx]
        idx += 1
        for nb in adj[cur]:
            if nb not in seen:
                seen.add(nb)
                comp.append(nb)
    if len(comp) != 6:
        return None
    comp.sort()
    h0 = build_bloch_hamiltonian(np.array([[0.0, 0.0]], dtype=np.float64), cell, params, state)[
        0
    ].numpy()
    idxs = [4 * s + a for s in comp for a in range(4)]
    h_sub = h0[np.ix_(idxs, idxs)]
    evals, evecs = np.linalg.eigh(h_sub)
    occ = evecs[:, evals < 0.0]
    p_occ = occ @ occ.conj().T
    om = np.real(-1j * (2.0 * p_occ - np.eye(24)))
    om = 0.5 * (om - om.T)
    return float(compute_gaussian_physical_weight_pfaffian(om))


def classify_multicell_order(
    state: MeanFieldState,
    cell: UnitCell,
    *,
    params: ModelParameters | None = None,
    mag_tol: float = 1e-2,
) -> tuple[OrderClassification, float, float | None]:
    """Classify order, bond anisotropy, and decoupled dimer/plaquette physical weight (w=0 ghosts)."""
    bond_norms = np.array(
        [float(np.linalg.norm(state.U[b])) for b in range(len(cell.bonds))], dtype=np.float64
    )
    mean_bn = float(np.mean(bond_norms))
    max_bn = float(np.max(bond_norms))
    min_bn = float(np.min(bond_norms))
    aniso = float((max_bn - min_bn) / max(1e-12, mean_bn)) if max_bn > 1e-8 else 0.0
    within_aniso = _within_bond_type_anisotropy(bond_norms, cell)

    sigma_mag, _ = compute_sublattice_magnetizations(state, cell)
    mag_norms = np.linalg.norm(sigma_mag, axis=1)
    max_mag = float(np.max(mag_norms))

    # Isolated 2-site dimer covering (e.g. ||U_z||_F = 2.0, ||U_x||_F = ||U_y||_F = 0)
    n_strong = int(np.sum(bond_norms > 0.5))
    if (
        max_mag < mag_tol
        and max_bn > 1.5
        and min_bn < 1e-2
        and n_strong == cell.num_sublattices // 2
    ):
        b_strong = int(np.argmax(bond_norms))
        b_obj = cell.bonds[b_strong]
        u_strong = state.U[b_strong]
        om2 = np.zeros((8, 8), dtype=np.float64)
        om2[:4, :4] = state.V[b_obj.sublattice_i]
        om2[4:, 4:] = state.V[b_obj.sublattice_j]
        om2[:4, 4:] = u_strong
        om2[4:, :4] = -u_strong.T
        w_dimer = compute_gaussian_physical_weight_pfaffian(om2)
        if w_dimer <= 1e-14:
            return "dimer_ghost_w0", aniso, w_dimer
        return "dimer_vbs_physical", aniso, w_dimer

    # Isolated 6-site Kekule-O hexagon covering (degree-2 strong bonds, zero inter-ring bonds)
    if (
        params is not None
        and cell.num_sublattices % 6 == 0
        and max_mag < mag_tol
        and max_bn > 1.0
        and min_bn < 1e-2
        and n_strong == cell.num_sublattices
    ):
        w_hex = _decoupled_6site_plaquette_weight(state, cell, params, bond_norms)
        if w_hex is not None:
            if w_hex <= 1e-14:
                return "plaquette_ghost_w0", aniso, w_hex
            return "kekule_bond", aniso, w_hex

    if max_mag < mag_tol:
        if within_aniso > 0.03:
            return "kekule_bond", aniso, None
        if aniso > 0.20:
            return "nematic_qsl", aniso, None
        return "qsl", aniso, None

    collinear = classify_magnetic_order(state, cell, mag_tol=mag_tol)
    if collinear == "fm":
        # Consistent with HC-02 KMF-2: a field-polarized entangled QSL retains O(1) Majorana bond
        # pairing (mean ||U_b||_F >= 0.25) and unsaturated magnetization (< 0.85), unlike factorized FM.
        # Inter-bond-type anisotropy under [110]/[001] fields is explicit C3 breaking, not Kekule order.
        if mean_bn >= 0.25 and float(np.mean(mag_norms)) < 0.85:
            return ("kekule_bond" if within_aniso > 0.03 else "qsl"), aniso, None
        return "fm", aniso, None
    if collinear in ("neel", "stripy", "zigzag"):
        return collinear, aniso, None

    # Check 120-degree coplanar order: require 3-sublattice multiple (>=6 sites, zero net spin,
    # coplanar rank <= 2, and >=50% off-diagonal spin cosines near +-1/2 so neither a single
    # tilted spin nor a 3D non-coplanar tetrahedron/antipodal arrangement triggers 120deg).
    unit_spins = sigma_mag / np.maximum(mag_norms[:, None], 1e-12)
    dots = unit_spins @ unit_spins.T
    off_diag = dots[~np.eye(cell.num_sublattices, dtype=bool)]
    net_pol = float(np.linalg.norm(np.mean(unit_spins, axis=0)))
    svals = np.linalg.svd(unit_spins, compute_uv=False)
    is_coplanar = bool(svals.size < 3 or float(svals[2]) < 0.15 * max(float(svals[0]), 1e-12))
    frac_120 = float(np.mean(np.abs(np.abs(off_diag) - 0.5) < 0.15)) if off_diag.size > 0 else 0.0
    if (
        cell.num_sublattices >= 6
        and cell.num_sublattices % 3 == 0
        and float(np.min(mag_norms)) > mag_tol
        and net_pol < 0.25
        and is_coplanar
        and frac_120 >= 0.50
    ):
        return "120deg", aniso, None
    return "noncollinear", aniso, None


def solve_single_seed_kkt(
    cell: UnitCell,
    params: ModelParameters,
    seed_name: str,
    seed_state: MeanFieldState,
    config: SolverConfig,
    *,
    kkt_tol: float = 1e-10,
) -> BranchSolveRecord:
    """Solve KKT-scMFT from one seed using DIIS with automatic damped-Picard/L-Broyden fallback."""
    best_st, best_met = solve_self_consistent_mean_field(cell, params, seed_state, config)

    def _is_good(met_conv: bool, g_res: float) -> bool:
        return bool(met_conv and g_res <= kkt_tol)

    if not _is_good(best_met.converged, best_met.final_gauge_residual) and (
        best_met.final_gauge_residual < 1.8
    ):
        # Fallback: damped Picard continuation from the seed (skipping runaway D_i=-1 saddles g >= 2)
        cfg_pic = replace(
            config,
            method="picard",
            mixing_alpha=0.35,
            lambda_step=min(config.lambda_step, 0.35),
            max_iterations=min(100, max(70, config.max_iterations)),
        )
        st_p, met_p = solve_self_consistent_mean_field(cell, params, seed_state, cfg_pic)
        if _is_good(met_p.converged, met_p.final_gauge_residual) or (
            met_p.final_gauge_residual < best_met.final_gauge_residual
            and max(met_p.final_correlator_residual, met_p.final_onsite_residual)
            < max(best_met.final_correlator_residual, best_met.final_onsite_residual)
        ):
            best_st, best_met = st_p, met_p

    energy = compute_gaussian_energy(best_st, cell, params).per_site
    order_lbl, aniso, w_dimer = classify_multicell_order(best_st, cell, params=params)
    sigma_mag, _ = compute_sublattice_magnetizations(best_st, cell)
    mean_mag = float(np.mean(np.linalg.norm(sigma_mag, axis=1)))
    u_norm = float(np.linalg.norm(best_st.U))
    corr_res = max(best_met.final_correlator_residual, best_met.final_onsite_residual)
    is_kkt = _is_good(best_met.converged, best_met.final_gauge_residual)
    is_ghost = bool(w_dimer is not None and w_dimer <= 1e-14)

    return BranchSolveRecord(
        cell_name=cell.name,
        seed_name=seed_name,
        converged=best_met.converged,
        iterations=best_met.iterations,
        energy_per_site=float(energy),
        max_gauge_residual=float(best_met.final_gauge_residual),
        correlator_residual=float(corr_res),
        order_label=order_lbl,
        mean_mag_norm=mean_mag,
        bond_frob_norm=u_norm,
        bond_anisotropy=aniso,
        dimer_physical_weight=w_dimer,
        is_kkt_admissible=is_kkt,
        is_dimer_zero_weight=is_ghost,
        state=best_st,
    )


def solve_multicell_competition(
    cell: UnitCell,
    params: ModelParameters,
    config: SolverConfig,
    *,
    seeds: dict[str, MeanFieldState] | None = None,
    kkt_tol: float = 1e-10,
) -> MultiCellPointResult:
    """Run competing seeds on ``cell`` and fail closed when no eligible KKT/physical branch exists.

    Zero-weight ghost filtering provides an unprojected diagnostic only; establishing physical phase
    ordering requires a positive-weight Gutzwiller-projected witness.
    """
    seed_map = make_multicell_seed_suite(cell, params) if seeds is None else seeds
    records = [
        solve_single_seed_kkt(cell, params, name, st, config, kkt_tol=kkt_tol)
        for name, st in seed_map.items()
    ]
    admissible = [r for r in records if r.is_kkt_admissible]
    phys_pool = [r for r in admissible if not r.is_dimer_zero_weight]
    # Fail closed when zero physical admissible branches exist (even if raw admissible ghosts exist).
    raw_winner = (
        min(admissible, key=lambda r: r.energy_per_site) if (admissible and phys_pool) else None
    )
    phys_winner = min(phys_pool, key=lambda r: r.energy_per_site) if phys_pool else None

    status: Literal["ok", "no_kkt_admissible", "only_zero_weight_ghosts"]
    if not admissible:
        status = "no_kkt_admissible"
    elif not phys_pool:
        status = "only_zero_weight_ghosts"
    else:
        status = "ok"

    # Flag if an admissible zero-weight ghost ties/beats the best admissible physical branch (or is sole admissible)
    ghost_artifact = any(
        r.is_dimer_zero_weight
        and (phys_winner is None or r.energy_per_site <= phys_winner.energy_per_site + 1e-7)
        for r in admissible
    )

    return MultiCellPointResult(
        cell_name=cell.name,
        branches=tuple(records),
        unprojected_winner=raw_winner,
        physical_unprojected_winner=phys_winner,
        had_zero_weight_dimer_artifact=ghost_artifact,
        status=status,
    )


__all__ = [
    "BranchSolveRecord",
    "MultiCellPointResult",
    "OrderClassification",
    "classify_multicell_order",
    "embed_2site_state_into_cell",
    "make_120deg_seed",
    "make_kekule_bond_seed",
    "make_multicell_seed_suite",
    "make_site_spin_seed",
    "make_tilted_zigzag_or_stripy_seed",
    "solve_multicell_competition",
    "solve_single_seed_kkt",
    "verify_multicell_folding_parity",
]
