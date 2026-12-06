"""Track F3B-01: Analytical phase-diagram skeleton (Klein duality, -J > 0 stability, RPA chi(q)).

Implements three analytical pillars before dense multi-cell phase-diagram sweeps:
1. Exact 4-sublattice Klein duality operator ``T_Klein`` on ``make_honeycomb_4site_rectangular``
   and ``make_honeycomb_supercell(2, 2)`` mapping ``(K, J) -> (K + 2J, -J)`` (FM <-> Stripy and
   Neel <-> Zigzag) with exact spectral and scMFT energy-functional invariance.
2. Exact polarized-limit KKT multiplier ``lambda^* = -h_eff`` and analytic gauge-stability
   criterion ``-J_coord > 0`` vs Bloch-sphere boundary saturation ``||m||_2 = 1/2``
   (``majorana_scmft_theory.tex`` v1.2 Sec. 4.2) across general ``(K, J, Gamma, Gamma', h)``.
3. Momentum-resolved static RPA susceptibility ``chi_MF(q)`` and Hermitian Gaussian fluctuation
   Hessian ``H_fluct(q) = I + S(q) W(q) S(q)`` around 2-site scMFT fixed points, identifying
   leading instability wavevectors ``q^*`` (Gamma 2-site, M 4-site, K 6-site, incommensurate).
"""

from __future__ import annotations

from dataclasses import dataclass
from math import sqrt
from typing import Literal

import numpy as np
import torch
from numpy.typing import NDArray
from scipy.optimize import brentq

from kitaev_mf.domain.constants import G_MATRICES, M_MATRICES, N_MATRICES
from kitaev_mf.domain.lattice import UnitCell, make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.correlators import compute_correlators_from_bloch
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian
from kitaev_mf.services.observables import compute_sublattice_magnetizations

MagneticOrderName = Literal["fm", "neel", "stripy", "zigzag", "paramagnetic", "other"]
InstabilityClass = Literal[
    "2site_Gamma", "4site_M_zigzag_stripy", "6site_K_120deg", "incommensurate_supercell"
]

# Klein four-group V_4 = {I, R_x, R_y, R_z} in SO(3) and their SO(4) Majorana lifts diag(1, R_s)
KLEIN_R3: dict[str, NDArray[np.float64]] = {
    "I": np.diag(np.array([1.0, 1.0, 1.0], dtype=np.float64)),
    "X": np.diag(np.array([1.0, -1.0, -1.0], dtype=np.float64)),
    "Y": np.diag(np.array([-1.0, 1.0, -1.0], dtype=np.float64)),
    "Z": np.diag(np.array([-1.0, -1.0, 1.0], dtype=np.float64)),
}
KLEIN_O4: dict[str, NDArray[np.float64]] = {
    k: np.diag(np.array([1.0, r[0, 0], r[1, 1], r[2, 2]], dtype=np.float64))
    for k, r in KLEIN_R3.items()
}


@dataclass(frozen=True, slots=True)
class KleinDualityVerification:
    """Exact verification of 4-sublattice Klein duality (K, J) <-> (K + 2J, -J)."""

    cell_name: str
    k_orig: float
    j_orig: float
    k_dual: float
    j_dual: float
    energy_orig_per_site: float
    energy_dual_per_site: float
    energy_diff: float
    max_spectral_diff: float
    fixed_point_equivariance_err: float
    oz_mixing_norm: float
    order_orig: MagneticOrderName
    order_dual: MagneticOrderName
    state_dual: MeanFieldState


@dataclass(frozen=True, slots=True)
class PolarizedStabilityReport:
    """Exact polarized-limit KKT multiplier, Bloch-sphere equilibrium, and -J > 0 stability."""

    j_coord_pauli: NDArray[np.float64]
    j_coord_spin: NDArray[np.float64]
    j_eigenvalues_spin: NDArray[np.float64]
    det_j_spin: float
    gauge_hessian_eigenvalues: NDArray[np.float64]
    is_gauge_stable: bool
    det_negative_but_indefinite: bool
    m_spin_eq: NDArray[np.float64]
    sigma_pauli_eq: NDArray[np.float64]
    is_bloch_boundary_saturated: bool
    h_eff_spin: NDArray[np.float64]
    lambda_v2_star: NDArray[np.float64]
    lambda_kmf_star: NDArray[np.float64]
    energy_per_site_pauli: float
    tangent_hessian_min_eig: float
    gamma_stability_window: tuple[float, float] | None


@dataclass(frozen=True, slots=True)
class RPAPointResult:
    """Static bare, KKT-projected, and RPA susceptibility & stability Hessian at wavevector q."""

    q_frac: NDArray[np.float64]
    chi_bare_spin: NDArray[np.complex128]
    chi_kkt_spin: NDArray[np.complex128]
    chi_rpa_spin: NDArray[np.complex128]
    fluctuation_hessian_min_eig: float
    fluctuation_hessian_eigs: NDArray[np.float64]
    spin_rpa_max_eig: float
    is_locally_stable: bool
    leading_spin_mode: NDArray[np.complex128]


@dataclass(frozen=True, slots=True)
class RPABZScanResult:
    """Brillouin-zone RPA instability scan identifying q^* and recommended magnetic unit cell."""

    q_grid: NDArray[np.float64]
    min_fluct_eigs: NDArray[np.float64]
    max_rpa_spin_eigs: NDArray[np.float64]
    q_star_frac: NDArray[np.float64]
    min_fluct_eig_global: float
    max_rpa_spin_eig_global: float
    instability_class: InstabilityClass
    recommended_unit_cell: str
    is_2site_stable_everywhere: bool
    uniform_chi_tensor: NDArray[np.float64]
    q_star_spin_frac: NDArray[np.float64]
    spin_instability_class: InstabilityClass


def klein_dual_parameters(params: ModelParameters) -> ModelParameters:
    """Return exact Klein-dual Kitaev-Heisenberg parameters ``(K, J) -> (K + 2J, -J)``."""
    for name, val in (
        ("Gamma", params.Gamma),
        ("Gamma_prime", params.Gamma_prime),
        ("D", params.D),
    ):
        if float(np.max(np.abs(np.asarray(val, dtype=np.float64)))) > 1e-14:
            raise ValueError(f"Uniform Klein duality requires {name} == 0, got {val!r}")
    if float(np.linalg.norm(params.h_vec)) > 1e-14:
        raise ValueError(f"Uniform Klein duality requires h == 0, got {params.h!r}")
    if isinstance(params.K, tuple) or isinstance(params.J, tuple):
        k_t = params.K if isinstance(params.K, tuple) else (float(params.K),) * 3
        j_t = params.J if isinstance(params.J, tuple) else (float(params.J),) * 3
        return ModelParameters(
            J=(-j_t[0], -j_t[1], -j_t[2]),
            K=(k_t[0] + 2.0 * j_t[0], k_t[1] + 2.0 * j_t[1], k_t[2] + 2.0 * j_t[2]),
            V0=params.V0,
        )
    return ModelParameters(
        J=-float(params.J), K=float(params.K) + 2.0 * float(params.J), V0=params.V0
    )


def klein_sublattice_labels(cell: UnitCell) -> tuple[tuple[str, ...], bool]:
    """Return per-sublattice Klein labels in ``{'I','X','Y','Z'}`` and ``O_Z`` twist flag."""
    if cell.name == "rectangular_4site" and cell.num_sublattices == 4:
        return ("I", "Z", "X", "Y"), True
    if cell.name.startswith("supercell_") and "x" in cell.name:
        n1, n2 = (int(x) for x in cell.name.split("_")[-1].split("x"))
        if n1 % 2 != 0 or n2 % 2 != 0:
            raise ValueError(f"Periodic Klein duality requires even supercell, got ({n1}, {n2})")
        a_tab = {(0, 0): "I", (1, 0): "X", (0, 1): "Y", (1, 1): "Z"}
        b_tab = {(0, 0): "Z", (1, 0): "Y", (0, 1): "X", (1, 1): "I"}
        labels = [""] * cell.num_sublattices
        for m2 in range(n2):
            for m1 in range(n1):
                i_a = 2 * (m1 + n1 * m2)
                labels[i_a], labels[i_a + 1] = a_tab[(m1 % 2, m2 % 2)], b_tab[(m1 % 2, m2 % 2)]
        return tuple(labels), False
    raise ValueError(
        f"Klein duality requires rectangular_4site or even supercell, got {cell.name!r}"
    )


def _rectangular_oz_mixing_norm(state: MeanFieldState) -> float:
    """Return max deviation from ``O_Z``-block-diagonality across ``V``, ``U``, and ``lambdas``."""
    for name, arr in (("V", state.V), ("U", state.U), ("lambdas", state.lambdas)):
        if not bool(np.all(np.isfinite(arr))):
            raise ValueError(f"Non-finite entries encountered in MeanFieldState.{name}")
    o_z = KLEIN_O4["Z"]
    r_z = KLEIN_R3["Z"]
    oz_mix = 0.0
    for s in range(state.V.shape[0]):
        oz_mix = max(oz_mix, float(np.max(np.abs(o_z @ state.V[s] @ o_z - state.V[s]))))
        oz_mix = max(oz_mix, float(np.max(np.abs(r_z @ state.lambdas[s] - state.lambdas[s]))))
    for b_idx in range(state.U.shape[0]):
        oz_mix = max(oz_mix, float(np.max(np.abs(o_z @ state.U[b_idx] @ o_z - state.U[b_idx]))))
    return oz_mix


def apply_klein_duality_state(
    state: MeanFieldState,
    cell: UnitCell,
    *,
    strict_domain: bool = True,
) -> MeanFieldState:
    """Apply exact 4-sublattice Klein operator ``T_Klein`` to a ``MeanFieldState``.

    On ``rectangular_4site`` (which carries an ``O_Z`` periodic boundary twist), exact duality
    holds strictly on the ``O_Z``-block-diagonal domain (``z``-polarized collinear orders and
    ``O_Z``-symmetric QSLs). When ``strict_domain=True`` (default), states with non-finite
    entries or off-block ``O_Z`` mixing ``> 1e-10`` raise ``ValueError``; use
    ``make_honeycomb_supercell(2, 2)`` for unrestricted ``x``, ``y``, or tilted spin orientations.
    """
    for name, arr in (("V", state.V), ("U", state.U), ("lambdas", state.lambdas)):
        if not bool(np.all(np.isfinite(arr))):
            raise ValueError(f"Non-finite entries encountered in MeanFieldState.{name}")
    labels, use_oz_twist = klein_sublattice_labels(cell)
    if use_oz_twist and strict_domain:
        oz_mix = _rectangular_oz_mixing_norm(state)
        if not np.isfinite(oz_mix) or oz_mix > 1e-10:
            raise ValueError(
                f"rectangular_4site Klein duality requires an O_Z-block-diagonal state "
                f"(oz_mixing_norm={oz_mix:.3e} > 1e-10); use make_honeycomb_supercell(2, 2) "
                f"for x, y, or tilted spin orientations."
            )
    num_sub = cell.num_sublattices
    v_dual = np.empty_like(state.V)
    lam_dual = np.empty_like(state.lambdas)

    for s in range(num_sub):
        o_s = KLEIN_O4[labels[s]]
        r_s = KLEIN_R3[labels[s]]
        v_s = o_s @ state.V[s] @ o_s
        v_dual[s] = 0.5 * (v_s - v_s.T)
        lam_dual[s] = r_s @ state.lambdas[s]

    u_dual = np.empty_like(state.U)
    o_z = KLEIN_O4["Z"]
    for b_idx, bond in enumerate(cell.bonds):
        o_i = KLEIN_O4[labels[bond.sublattice_i]]
        o_j = KLEIN_O4[labels[bond.sublattice_j]]
        if use_oz_twist and ((bond.cell_offset[0] + bond.cell_offset[1]) % 2 != 0):
            o_j = o_j @ o_z
        u_dual[b_idx] = o_i @ state.U[b_idx] @ o_j

    return MeanFieldState(U=u_dual, V=v_dual, lambdas=lam_dual)


def make_magnetic_order_seed(
    cell: UnitCell,
    order: Literal["fm", "neel", "stripy", "zigzag"],
    *,
    axis: Literal["x", "y", "z"] = "z",
) -> MeanFieldState:
    """Construct canonical polarized FM, Neel, ``axis``-Stripy, or ``axis``-Zigzag seed.

    Here ``axis`` specifies both the spin polarization axis and, for ``"stripy"`` / ``"zigzag"``,
    the Klein-dual magnetic domain (``a``-Stripy has ``a``-bonds ferromagnetic and the other
    two bond types antiferromagnetic; ``a``-Zigzag has ``a``-bonds antiferromagnetic and the
    other two ferromagnetic). Because ``rectangular_4site`` only fits the periodic ``z``-bond
    domain (``axis="z"``) for Stripy/Zigzag, requesting ``axis in {"x", "y"}`` for Stripy or
    Zigzag on ``rectangular_4site`` raises ``ValueError``; use ``make_honeycomb_supercell(2, 2)``
    for ``x``/``y`` Stripy or Zigzag domains.
    """
    labels, use_oz_twist = klein_sublattice_labels(cell)
    if use_oz_twist and order in {"stripy", "zigzag"} and axis != "z":
        raise ValueError(
            f"rectangular_4site cannot represent periodic {axis}-{order} domain "
            f"(only axis='z' is compatible with its boundary twist); use "
            f"make_honeycomb_supercell(2, 2) for x/y {order} domains."
        )
    axis_idx = {"x": 1, "y": 2, "z": 3}[axis]
    m_mat = M_MATRICES[axis_idx]
    r_axis_diag = {"x": 0, "y": 1, "z": 2}[axis]
    v_arr = np.zeros((cell.num_sublattices, 4, 4), dtype=np.float64)

    for s in range(cell.num_sublattices):
        is_b = (s % 2) == 1
        if order == "fm":
            sgn = 1.0
        elif order == "neel":
            sgn = -1.0 if is_b else 1.0
        elif order == "stripy":
            sgn = float(KLEIN_R3[labels[s]][r_axis_diag, r_axis_diag])
        elif order == "zigzag":
            sgn = float(KLEIN_R3[labels[s]][r_axis_diag, r_axis_diag]) * (-1.0 if is_b else 1.0)
        else:
            raise ValueError(f"Unsupported magnetic order {order!r}")
        v_arr[s] = sgn * m_mat

    return MeanFieldState(
        U=np.zeros((len(cell.bonds), 4, 4), dtype=np.float64),
        V=v_arr,
        lambdas=np.zeros((cell.num_sublattices, 3), dtype=np.float64),
    )


def classify_magnetic_order(
    state: MeanFieldState,
    cell: UnitCell,
    *,
    mag_tol: float = 1e-2,
) -> MagneticOrderName:
    """Classify collinear magnetic order on a honeycomb cell via bond dot-product signatures."""
    sigma_mag, _ = compute_sublattice_magnetizations(state, cell)
    norms = np.linalg.norm(sigma_mag, axis=1)
    if float(np.max(norms)) < mag_tol:
        return "paramagnetic"

    bond_dots: dict[int, list[float]] = {1: [], 2: [], 3: []}
    for bond in cell.bonds:
        si, sj = bond.sublattice_i, bond.sublattice_j
        denom = max(1e-12, float(norms[si] * norms[sj]))
        bond_dots[bond.bond_type].append(float(np.dot(sigma_mag[si], sigma_mag[sj]) / denom))

    means = [float(np.mean(bond_dots[bt])) for bt in (1, 2, 3)]
    n_pos = sum(1 for m in means if m > 0.5)
    n_neg = sum(1 for m in means if m < -0.5)
    if n_pos == 3:
        return "fm"
    if n_neg == 3:
        return "neel"
    if n_pos == 1 and n_neg == 2:
        return "stripy"
    if n_pos == 2 and n_neg == 1:
        return "zigzag"
    return "other"


def verify_klein_duality_invariance(
    cell: UnitCell,
    k_val: float,
    j_val: float,
    state: MeanFieldState,
    *,
    k_grid_shape: tuple[int, int] = (8, 8),
) -> KleinDualityVerification:
    """Verify exact energy, Bloch-spectrum, and fixed-point invariance under ``T_Klein``."""
    _, use_oz_twist = klein_sublattice_labels(cell)
    if use_oz_twist and (k_grid_shape[0] % 2 != 0 or k_grid_shape[1] % 2 != 0):
        raise ValueError(
            "rectangular_4site Klein duality verification requires an even k_grid_shape so the BZ "
            f"mesh closes under the (1/2, 1/2) twist shift; got {k_grid_shape!r}."
        )
    params_orig = ModelParameters(K=k_val, J=j_val)
    params_dual = klein_dual_parameters(params_orig)
    state_dual = apply_klein_duality_state(state, cell)

    e_orig = compute_gaussian_energy(state, cell, params_orig).per_site
    e_dual = compute_gaussian_energy(state_dual, cell, params_dual).per_site
    e_diff = abs(e_orig - e_dual)

    # Measure O_Z off-block mixing norm (enforced on rectangular_4site inside apply_klein_duality_state)
    oz_mix = _rectangular_oz_mixing_norm(state)

    k_grid = cell.make_k_grid(*k_grid_shape)
    h_orig = build_bloch_hamiltonian(k_grid, cell, params_orig, state)
    h_dual = build_bloch_hamiltonian(k_grid, cell, params_dual, state_dual)
    evals_orig = np.sort(torch.linalg.eigvalsh(h_orig).numpy().ravel())
    evals_dual = np.sort(torch.linalg.eigvalsh(h_dual).numpy().ravel())
    max_spec_diff = float(np.max(np.abs(evals_orig - evals_dual)))

    u_orig_out, v_orig_out = compute_correlators_from_bloch(h_orig, cell, k_grid)
    u_dual_out, v_dual_out = compute_correlators_from_bloch(h_dual, cell, k_grid)
    mapped_out = apply_klein_duality_state(
        MeanFieldState(U=u_orig_out, V=v_orig_out, lambdas=state.lambdas.copy()), cell
    )
    fp_err = max(
        float(np.max(np.abs(mapped_out.U - u_dual_out))),
        float(np.max(np.abs(mapped_out.V - v_dual_out))),
    )

    return KleinDualityVerification(
        cell_name=cell.name,
        k_orig=float(k_val),
        j_orig=float(j_val),
        k_dual=float(k_val + 2.0 * j_val),
        j_dual=float(-j_val),
        energy_orig_per_site=e_orig,
        energy_dual_per_site=e_dual,
        energy_diff=e_diff,
        max_spectral_diff=max_spec_diff,
        fixed_point_equivariance_err=fp_err,
        oz_mixing_norm=oz_mix,
        order_orig=classify_magnetic_order(state, cell),
        order_dual=classify_magnetic_order(state_dual, cell),
        state_dual=state_dual,
    )


def _solve_ball_qcqp(
    j_mat: NDArray[np.float64],
    h_vec: NDArray[np.float64],
    radius: float = 0.5,
) -> tuple[NDArray[np.float64], float, bool]:
    """Exactly minimize ``(1/2) m^T J m - h^T m`` over the closed ball ``||m||_2 <= radius``."""
    eigvals, eigvecs = np.linalg.eigh(j_mat)
    h_rot = eigvecs.T @ h_vec
    mu_min = float(eigvals[0])

    # Case 1: strictly positive definite J with unconstrained minimum inside the open ball
    if mu_min > 1e-13:
        m_unc = eigvecs @ (h_rot / eigvals)
        if float(np.linalg.norm(m_unc)) < radius - 1e-13:
            return m_unc, 0.0, False

    # Case 2: boundary saturation ||m||_2 = radius solving (J + nu I) m = h with nu >= max(0, -mu_min)
    nu_floor = max(0.0, -mu_min)
    min_mask = np.abs(eigvals - mu_min) <= 1e-12 * max(1.0, float(np.max(np.abs(eigvals))))
    h_min_norm = float(np.linalg.norm(h_rot[min_mask]))

    def _norm_sq(nu: float) -> float:
        return float(np.sum((h_rot / (eigvals + nu)) ** 2))

    # Hard case: h orthogonal to lowest eigenspace
    if h_min_norm <= 1e-13 * max(1.0, float(np.linalg.norm(h_rot))):
        other_mask = ~min_mask
        m_rot = np.zeros(3, dtype=np.float64)
        if np.any(other_mask):
            m_rot[other_mask] = h_rot[other_mask] / (eigvals[other_mask] + nu_floor)
        rem_sq = radius**2 - float(np.dot(m_rot, m_rot))
        if rem_sq >= -1e-13:
            first_min = int(np.where(min_mask)[0][0])
            m_rot[first_min] = sqrt(max(0.0, rem_sq))
            return np.asarray(eigvecs @ m_rot, dtype=np.float64), nu_floor, True

    # Regular boundary secular root: monotonically decreasing _norm_sq(nu) = radius^2
    h_tot = max(float(np.linalg.norm(h_rot)), 1e-12)
    lo = nu_floor + 1e-12 * max(1.0, abs(mu_min), h_tot)
    while _norm_sq(lo) < radius**2 and lo > nu_floor + 1e-15:
        lo = 0.5 * (nu_floor + lo)
    hi = nu_floor + max(1.0, h_tot / radius + float(np.max(np.abs(eigvals))))
    while _norm_sq(hi) > radius**2:
        hi = nu_floor + 2.0 * (hi - nu_floor)
    nu_star = float(brentq(lambda nu: _norm_sq(nu) - radius**2, lo, hi, xtol=1e-14, rtol=1e-14))
    m_star = np.asarray(eigvecs @ (h_rot / (eigvals + nu_star)), dtype=np.float64)
    return m_star, nu_star, True


def analyze_polarized_stability(
    params: ModelParameters,
    *,
    eta: float = -1.0,
) -> PolarizedStabilityReport:
    """Compute exact polarized-limit KKT multiplier, Bloch-ball minimum, and ``-J > 0`` stability."""
    j_pauli = np.zeros((3, 3), dtype=np.float64)
    for bt in (1, 2, 3):
        jb = params.exchange_matrix(bt)
        j_pauli += 0.5 * (jb + jb.T)
    j_spin = 4.0 * j_pauli
    h_spin = 2.0 * params.h_vec

    j_eigs = np.asarray(np.linalg.eigvalsh(j_spin), dtype=np.float64)
    det_j = float(np.linalg.det(j_spin))
    gauge_hess_eigs = np.asarray(np.sort(-float(eta**2) * j_eigs), dtype=np.float64)
    # Require strictly positive gauge curvature across all 3 local gauge directions
    # (in particular, eta = 0 gives zero gauge curvature [0, 0, 0] and is not strictly stable).
    is_gauge_stable = bool(float(gauge_hess_eigs[0]) > 1e-12)
    det_neg_indef = bool(det_j < -1e-12 and float(j_eigs[-1]) >= -1e-12)

    m_star, nu_star, saturated = _solve_ball_qcqp(j_spin, h_spin, radius=0.5)
    sigma_eq = 2.0 * m_star
    h_eff = h_spin - j_spin @ m_star
    lam_v2 = float(eta) * h_eff
    lam_kmf = -0.5 * lam_v2
    e_site = float(0.5 * float(m_star @ j_spin @ m_star) - float(h_spin @ m_star))

    if saturated:
        m_hat = m_star / max(1e-15, float(np.linalg.norm(m_star)))
        p_tan = np.eye(3, dtype=np.float64) - np.outer(m_hat, m_hat)
        # Project (J + nu I) onto the 2D tangent plane to the Bloch sphere
        h_full = p_tan @ (j_spin + nu_star * np.eye(3, dtype=np.float64)) @ p_tan
        tan_eigs = np.sort(np.linalg.eigvalsh(h_full))
        # Remove the trivial normal eigenvalue 0
        normal_idx = int(np.argmin(np.abs(tan_eigs)))
        tan_min = float(np.min(np.delete(tan_eigs, normal_idx)))
    else:
        tan_min = float(j_eigs[0])

    gamma_win: tuple[float, float] | None = None
    if (
        not isinstance(params.K, tuple)
        and not isinstance(params.J, tuple)
        and not isinstance(params.Gamma_prime, tuple)
    ):
        base = 3.0 * float(params.J) + float(params.K)
        gp = float(params.Gamma_prime)
        if base < 0.0:
            gamma_win = (base - 2.0 * gp, -0.5 * base - 2.0 * gp)

    return PolarizedStabilityReport(
        j_coord_pauli=j_pauli,
        j_coord_spin=j_spin,
        j_eigenvalues_spin=j_eigs,
        det_j_spin=det_j,
        gauge_hessian_eigenvalues=gauge_hess_eigs,
        is_gauge_stable=is_gauge_stable,
        det_negative_but_indefinite=det_neg_indef,
        m_spin_eq=m_star,
        sigma_pauli_eq=sigma_eq,
        is_bloch_boundary_saturated=saturated,
        h_eff_spin=h_eff,
        lambda_v2_star=lam_v2,
        lambda_kmf_star=lam_kmf,
        energy_per_site_pauli=e_site,
        tangent_hessian_min_eig=tan_min,
        gamma_stability_window=gamma_win,
    )


def build_exact_polarized_kkt_state(
    cell: UnitCell,
    params: ModelParameters,
    *,
    allow_mixed_interior: bool = False,
) -> tuple[MeanFieldState, PolarizedStabilityReport]:
    """Construct the exact KKT-stationary polarized ``MeanFieldState`` and its stability report.

    Raises ``ValueError`` when the Bloch-ball minimizer sits strictly in the interior
    (``||m*||_2 < 1/2``, ``h_eff = 0``, ``H(k) = 0``), which corresponds to a degenerate mixed
    density rather than a pure polarized scMFT fixed point (unless ``allow_mixed_interior=True``).
    """
    rep = analyze_polarized_stability(params, eta=-1.0)
    if not rep.is_bloch_boundary_saturated and not allow_mixed_interior:
        raise ValueError(
            "Bloch-ball minimizer is an interior mixed state (||sigma_eq||_2 < 1, h_eff = 0, "
            "H(k) = 0) rather than a pure polarized scMFT fixed point; pass "
            "allow_mixed_interior=True to inspect its MeanFieldState."
        )
    s_eq = rep.sigma_pauli_eq
    v_single = s_eq[0] * M_MATRICES[1] + s_eq[1] * M_MATRICES[2] + s_eq[2] * M_MATRICES[3]
    v_arr = np.stack([v_single.copy() for _ in range(cell.num_sublattices)], axis=0)
    lam_arr = np.stack([rep.lambda_kmf_star.copy() for _ in range(cell.num_sublattices)], axis=0)
    state = MeanFieldState(
        U=np.zeros((len(cell.bonds), 4, 4), dtype=np.float64),
        V=v_arr,
        lambdas=lam_arr,
    )
    return state, rep


def _build_rpa_vertices_and_interaction(
    k_grid: NDArray[np.float64],
    q_frac: NDArray[np.float64],
    cell: UnitCell,
    params: ModelParameters,
    *,
    include_fock: bool = True,
) -> tuple[NDArray[np.complex128], NDArray[np.complex128], int]:
    """Build RPA vertex tensor ``V_all`` (n_ch, N_k, 8, 8) and interaction matrix ``W(q)``."""
    n_k = k_grid.shape[0]
    num_sub = cell.num_sublattices
    if num_sub != 2:
        raise ValueError(f"Momentum-resolved RPA currently targets 2-site cell, got {num_sub}")
    dim = 4 * num_sub
    n_spin = 6
    n_gauge = 6
    n_fock = 48 if include_fock else 0
    n_x = n_spin + n_fock
    n_tot = n_x + n_gauge

    v_all = np.zeros((n_tot, n_k, dim, dim), dtype=np.complex128)
    # 0..5: spin channels (sub, a) with V = (i/2) N^a
    for s in range(2):
        for a in (1, 2, 3):
            v_all[3 * s + (a - 1), :, 4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = 0.5j * N_MATRICES[a]

    # 6..53 (optional): Fock bond channels (b, mu, nu)
    if include_fock:
        k1, k2 = k_grid[:, 0], k_grid[:, 1]
        q1, q2 = float(q_frac[0]), float(q_frac[1])
        for b_idx, bond in enumerate(cell.bonds):
            n1, n2 = bond.cell_offset
            ph_k = np.exp(1.0j * 2.0 * np.pi * (k1 * n1 + k2 * n2))
            ph_kq = np.exp(-1.0j * 2.0 * np.pi * ((k1 + q1) * n1 + (k2 + q2) * n2))
            base = n_spin + 16 * b_idx
            for mu in range(4):
                for nu in range(4):
                    ch = base + 4 * mu + nu
                    v_all[ch, :, mu, 4 + nu] = 0.5j * ph_k
                    v_all[ch, :, 4 + nu, mu] = -0.5j * ph_kq

    # Last 6 channels: local gauge constraint operators (sub, g) with V = (i/4) G^g
    for s in range(2):
        for g in (1, 2, 3):
            v_all[n_x + 3 * s + (g - 1), :, 4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = (
                0.25j * G_MATRICES[g]
            )

    # Exact Hermitian interaction matrix W(q) = blockdiag(J_H(q), K_0, K_1, K_2)
    w_mat = np.zeros((n_x, n_x), dtype=np.complex128)
    j_ab = np.zeros((3, 3), dtype=np.complex128)
    q1, q2 = float(q_frac[0]), float(q_frac[1])
    for bond in cell.bonds:
        n1, n2 = bond.cell_offset
        ph = np.exp(1.0j * 2.0 * np.pi * (q1 * n1 + q2 * n2))
        j_ab += params.exchange_matrix(bond.bond_type).astype(np.complex128) * ph
    w_mat[0:3, 3:6] = j_ab
    w_mat[3:6, 0:3] = j_ab.conj().T

    if include_fock:
        for b_idx, bond in enumerate(cell.bonds):
            j_b = params.exchange_matrix(bond.bond_type)
            k_blk = np.zeros((16, 16), dtype=np.float64)
            for a in (1, 2, 3):
                for b_a in (1, 2, 3):
                    j_v = float(j_b[a - 1, b_a - 1])
                    if j_v != 0.0:
                        k_blk -= j_v * np.kron(N_MATRICES[a], N_MATRICES[b_a])
            sl = slice(n_spin + 16 * b_idx, n_spin + 16 * (b_idx + 1))
            w_mat[sl, sl] = k_blk.astype(np.complex128)

    return v_all, w_mat, n_x


def compute_rpa_susceptibility_at_q(
    q_frac: NDArray[np.float64] | tuple[float, float],
    params: ModelParameters,
    state: MeanFieldState,
    *,
    k_grid_shape: tuple[int, int] = (12, 12),
    include_fock: bool = True,
    broadening: float = 1e-10,
    cell: UnitCell | None = None,
    _cached_base: tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.complex128]]
    | None = None,
) -> RPAPointResult:
    """Compute static bare, KKT-projected, and RPA susceptibility & fluctuation Hessian at ``q``."""
    u_cell = make_honeycomb_2site() if cell is None else cell
    q_arr = np.asarray(q_frac, dtype=np.float64)
    if q_arr.shape != (2,):
        raise ValueError(f"q_frac must have shape (2,), got {q_arr.shape}")

    if _cached_base is None:
        k_grid = u_cell.make_k_grid(*k_grid_shape)
        h0 = build_bloch_hamiltonian(k_grid, u_cell, params, state).numpy()
        e0, u0 = np.linalg.eigh(h0)
    else:
        k_grid, e0, u0 = _cached_base

    n_k = k_grid.shape[0]
    k_plus_q = (k_grid + q_arr[None, :]) % 1.0
    hq = build_bloch_hamiltonian(k_plus_q, u_cell, params, state).numpy()
    eq, uq = np.linalg.eigh(hq)

    f0 = np.where(e0 < -1e-12, 1.0, np.where(e0 > 1e-12, 0.0, 0.5))
    fq = np.where(eq < -1e-12, 1.0, np.where(eq > 1e-12, 0.0, 0.5))
    df = fq[:, :, None] - f0[:, None, :]
    de = e0[:, None, :] - eq[:, :, None]
    w_lind = np.where(np.abs(df) > 1e-14, (df * de) / (de * de + broadening * broadening), 0.0)
    w_lind = np.maximum(w_lind, 0.0)

    v_all, w_int, n_x = _build_rpa_vertices_and_interaction(
        k_grid, q_arr, u_cell, params, include_fock=include_fock
    )
    m_mat = np.einsum("kim,ckij,kjn->ckmn", uq.conj(), v_all, u0, optimize=True)
    n_tot = v_all.shape[0]
    a_flat = (m_mat * np.sqrt(w_lind)[None, :, :, :]).reshape(n_tot, -1)
    chi0 = (2.0 / float(n_k)) * (a_flat.conj() @ a_flat.T)
    chi0 = 0.5 * (chi0 + chi0.conj().T)

    # KKT Schur complement eliminating linearized gauge constraint delta g(q) = 0
    chi_xx = chi0[:n_x, :n_x]
    chi_xg = chi0[:n_x, n_x:]
    chi_gg = chi0[n_x:, n_x:]
    chi_gg_pinv = np.linalg.pinv(chi_gg, rcond=1e-12)
    chi_kkt = chi_xx - chi_xg @ chi_gg_pinv @ chi_xg.conj().T
    chi_kkt = 0.5 * (chi_kkt + chi_kkt.conj().T)

    # Whitened Hermitian Gaussian fluctuation Hessian: H_fluct(q) = I + S(q) W(q) S(q)
    kkt_vals, kkt_vecs = np.linalg.eigh(chi_kkt)
    kkt_vals = np.maximum(kkt_vals, 0.0)
    s_half = (kkt_vecs * np.sqrt(kkt_vals)[None, :]) @ kkt_vecs.conj().T
    h_fluct = np.eye(n_x, dtype=np.complex128) + s_half @ w_int @ s_half
    h_fluct = 0.5 * (h_fluct + h_fluct.conj().T)
    fluct_eigs, fluct_vecs = np.linalg.eigh(h_fluct)

    # Full RPA susceptibility chi_RPA = S (H_fluct)^{-1} S (regularized safely if unstable)
    inv_diag = np.where(np.abs(fluct_eigs) > 1e-12, 1.0 / fluct_eigs, np.sign(fluct_eigs) * 1e12)
    chi_rpa = s_half @ ((fluct_vecs * inv_diag[None, :]) @ fluct_vecs.conj().T) @ s_half
    chi_rpa = 0.5 * (chi_rpa + chi_rpa.conj().T)
    chi_rpa_spin = chi_rpa[:6, :6]

    spin_eigs, spin_vecs = np.linalg.eigh(chi_rpa_spin)
    top_idx = int(np.argmax(spin_eigs))
    # Leading spin mode from softest fluctuation eigenmode if unstable, else largest spin chi
    min_fluct = float(fluct_eigs[0])
    if min_fluct <= 0.0:
        soft_mode = s_half @ fluct_vecs[:, 0]
        lead_spin = soft_mode[:6]
        nrm = float(np.linalg.norm(lead_spin))
        lead_spin = lead_spin / nrm if nrm > 1e-14 else spin_vecs[:, top_idx]
    else:
        lead_spin = spin_vecs[:, top_idx]

    return RPAPointResult(
        q_frac=q_arr,
        chi_bare_spin=chi0[:6, :6],
        chi_kkt_spin=chi_kkt[:6, :6],
        chi_rpa_spin=chi_rpa_spin,
        fluctuation_hessian_min_eig=min_fluct,
        fluctuation_hessian_eigs=fluct_eigs,
        spin_rpa_max_eig=float(spin_eigs[top_idx]),
        is_locally_stable=bool(min_fluct > 1e-9),
        leading_spin_mode=lead_spin,
    )


def classify_instability_wavevector(
    q_frac: NDArray[np.float64],
    *,
    tol: float = 0.04,
) -> tuple[InstabilityClass, str]:
    """Classify leading ordering wavevector ``q*`` into its commensurate magnetic unit cell."""
    q = np.mod(np.asarray(q_frac, dtype=np.float64), 1.0)

    def _dist(ref: tuple[float, float]) -> float:
        d = np.abs(q - np.array(ref, dtype=np.float64))
        d = np.minimum(d, 1.0 - d)
        return float(np.linalg.norm(d))

    if _dist((0.0, 0.0)) < tol:
        return "2site_Gamma", "make_honeycomb_2site (2 sites: FM / Neel)"

    # Rectangular 4-site translations are A1 = a1 - a2, A2 = a1 + a2 -> q.A = (q1 - q2, q1 + q2) mod 1.
    # Only M3 = (0.5, 0.5) has q.A = (0, 0) (periodic in rectangular_4site);
    # M1 = (0.5, 0) and M2 = (0, 0.5) have q.A = (0.5, 0.5) and require supercell(2, 2) or oblique 4-site cells.
    if _dist((0.5, 0.5)) < tol:
        return (
            "4site_M_zigzag_stripy",
            "make_honeycomb_4site_rectangular (4 sites; q.A=(0,0) periodic) or supercell(2, 2) (8 sites)",
        )
    if min(_dist((0.5, 0.0)), _dist((0.0, 0.5))) < tol:
        return (
            "4site_M_zigzag_stripy",
            "make_honeycomb_supercell(2, 2) (8 sites) or 4-site oblique supercell (q.A_rect=(0.5,0.5) incommensurate)",
        )
    if min(_dist((1.0 / 3.0, 2.0 / 3.0)), _dist((2.0 / 3.0, 1.0 / 3.0))) < tol:
        return (
            "6site_K_120deg",
            "minimal sqrt(3)xsqrt(3) 6-site supercell or make_honeycomb_supercell(3, 3) (18 sites)",
        )
    return "incommensurate_supercell", "large multi-cell supercell / real-space torus"


def scan_rpa_brillouin_zone(
    params: ModelParameters,
    state: MeanFieldState,
    *,
    k_grid_shape: tuple[int, int] = (12, 12),
    q_grid_shape: tuple[int, int] = (6, 6),
    include_fock: bool = True,
    broadening: float = 1e-10,
) -> RPABZScanResult:
    """Scan static RPA stability Hessian & spin susceptibility over the Brillouin zone."""
    cell = make_honeycomb_2site()
    k_grid = cell.make_k_grid(*k_grid_shape)
    h0 = build_bloch_hamiltonian(k_grid, cell, params, state).numpy()
    e0, u0 = np.linalg.eigh(h0)
    cached = (k_grid, e0, u0)

    q_mesh = cell.make_k_grid(*q_grid_shape)
    high_sym = np.array(
        [[0.0, 0.0], [0.5, 0.0], [0.0, 0.5], [0.5, 0.5], [1 / 3, 2 / 3], [2 / 3, 1 / 3]],
        dtype=np.float64,
    )
    q_list: list[NDArray[np.float64]] = list(high_sym)
    for pt in q_mesh:
        if all(
            float(np.linalg.norm(np.minimum(np.abs(pt - ex), 1.0 - np.abs(pt - ex)))) > 1e-9
            for ex in q_list
        ):
            q_list.append(pt)
    q_all = np.vstack(q_list)

    min_flucts = np.empty(q_all.shape[0], dtype=np.float64)
    max_chis = np.empty(q_all.shape[0], dtype=np.float64)
    uniform_chi = np.zeros((3, 3), dtype=np.float64)
    for idx_q in range(q_all.shape[0]):
        pt_res = compute_rpa_susceptibility_at_q(
            q_all[idx_q],
            params,
            state,
            k_grid_shape=k_grid_shape,
            include_fock=include_fock,
            broadening=broadening,
            cell=cell,
            _cached_base=cached,
        )
        min_flucts[idx_q] = pt_res.fluctuation_hessian_min_eig
        max_chis[idx_q] = pt_res.spin_rpa_max_eig
        if idx_q == 0:
            c6 = pt_res.chi_rpa_spin
            uniform_chi = np.asarray(
                (c6[0:3, 0:3] + c6[0:3, 3:6] + c6[3:6, 0:3] + c6[3:6, 3:6]).real, dtype=np.float64
            )

    best_idx = int(np.argmin(min_flucts))
    q_star = q_all[best_idx]
    inst_cls, rec_cell = classify_instability_wavevector(q_star)
    best_spin_idx = int(np.argmax(max_chis))
    q_star_spin = q_all[best_spin_idx]
    spin_cls, _ = classify_instability_wavevector(q_star_spin)
    return RPABZScanResult(
        q_grid=q_all,
        min_fluct_eigs=min_flucts,
        max_rpa_spin_eigs=max_chis,
        q_star_frac=q_star,
        min_fluct_eig_global=float(min_flucts[best_idx]),
        max_rpa_spin_eig_global=float(max_chis[best_spin_idx]),
        instability_class=inst_cls,
        recommended_unit_cell=rec_cell,
        is_2site_stable_everywhere=bool(float(min_flucts[best_idx]) > 1e-9),
        uniform_chi_tensor=uniform_chi,
        q_star_spin_frac=q_star_spin,
        spin_instability_class=spin_cls,
    )


__all__ = [
    "KLEIN_O4",
    "KLEIN_R3",
    "InstabilityClass",
    "KleinDualityVerification",
    "MagneticOrderName",
    "PolarizedStabilityReport",
    "RPABZScanResult",
    "RPAPointResult",
    "analyze_polarized_stability",
    "apply_klein_duality_state",
    "build_exact_polarized_kkt_state",
    "classify_instability_wavevector",
    "classify_magnetic_order",
    "compute_rpa_susceptibility_at_q",
    "klein_dual_parameters",
    "klein_sublattice_labels",
    "make_magnetic_order_seed",
    "scan_rpa_brillouin_zone",
    "verify_klein_duality_invariance",
]
