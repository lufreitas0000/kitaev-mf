"""Self-consistent matrix-sign purification loops for real-space honeycomb torus clusters.

Extracted from :mod:`kitaev_mf.services.real_space` to keep real-space torus geometry/flux
assembly and outer fixed-point purification orchestration modular and below 900 LOC.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any, Literal, TypeVar

import numpy as np

from kitaev_mf.domain.constants import G_MATRICES
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import InhomogeneousMeanFieldState, MeanFieldState
from kitaev_mf.services.fixed_point import JointAndersonSolver, LimitedMemoryBroydenSolver
from kitaev_mf.services.purification import purify_newton_schulz

if TYPE_CHECKING:
    from kitaev_mf.services.real_space import RealSpaceTorusCluster

_StateT = TypeVar("_StateT", MeanFieldState, InhomogeneousMeanFieldState)


def run_torus_purification_loop(
    cluster: RealSpaceTorusCluster,
    params: ModelParameters,
    initial_state: _StateT,
    extract_fn: Callable[[np.ndarray, np.ndarray], _StateT],
    gauge_res_fn: Callable[[np.ndarray], np.ndarray],
    build_state_fn: Callable[[np.ndarray, np.ndarray, np.ndarray], _StateT],
    pack_fn: Callable[[_StateT], np.ndarray],
    unpack_fn: Callable[[np.ndarray], _StateT],
    max_iter: int,
    tol: float,
    accelerator: Literal["picard", "diis", "lbroyden"],
    mixing_alpha: float,
    lambda_step: float,
    diis_history_depth: int,
    lbroyden_history_size: int,
    warm_start: bool,
    purify_tol: float,
    purify_max_iter: int,
    flipped_bonds: Sequence[tuple[int, int, int]] | None,
    bond_disorder: dict[tuple[int, int, int], float] | None,
    site_vacancies: set[int] | None,
) -> tuple[np.ndarray, _StateT, dict[str, Any]]:
    """Shared outer fixed-point purification loop for homogeneous and inhomogeneous torus states."""
    if max_iter < 1:
        raise ValueError(f"max_iter must be >= 1, got {max_iter}")
    if accelerator not in ("picard", "diis", "lbroyden"):
        raise ValueError(f"Unknown accelerator: {accelerator!r}")

    curr_state = initial_state
    prev_omega: np.ndarray | None = None
    total_gemm = 0
    total_purify_iter = 0
    history_res: list[float] = []
    converged = False

    accel_engine: Any = None
    if accelerator == "diis":
        accel_engine = JointAndersonSolver(history_depth=diis_history_depth, beta=mixing_alpha)
    elif accelerator == "lbroyden":
        accel_engine = LimitedMemoryBroydenSolver(
            history_size=lbroyden_history_size, alpha=mixing_alpha
        )

    for _it in range(max_iter):
        A = cluster.assemble_skew_hamiltonian(
            params,
            curr_state,
            flipped_bonds=flipped_bonds,
            bond_disorder=bond_disorder,
            site_vacancies=site_vacancies,
        )

        warm_arg = prev_omega if warm_start else None
        omega_next, p_met = purify_newton_schulz(
            A, warm_start=warm_arg, tol=purify_tol, max_iter=purify_max_iter
        )
        total_gemm += p_met.gemm_calls
        total_purify_iter += p_met.iterations
        prev_omega = omega_next

        state_next_raw = extract_fn(omega_next, curr_state.lambdas)
        g_res = gauge_res_fn(state_next_raw.V)
        lambda_target = curr_state.lambdas - lambda_step * g_res

        diff_u = float(np.max(np.abs(state_next_raw.U - curr_state.U)))
        diff_v = float(np.max(np.abs(state_next_raw.V - curr_state.V)))
        max_g = float(np.max(np.abs(g_res)))
        total_res = max(diff_u, diff_v, max_g)
        history_res.append(total_res)

        if total_res < tol:
            converged = True
            curr_state = build_state_fn(state_next_raw.U, state_next_raw.V, lambda_target)
            break

        if accel_engine is not None:
            x_curr = pack_fn(curr_state)
            phi_curr = pack_fn(build_state_fn(state_next_raw.U, state_next_raw.V, lambda_target))
            x_next, _ = accel_engine.step(x_curr, phi_curr)
            curr_state = unpack_fn(x_next)
        else:
            u_mixed = (1.0 - mixing_alpha) * curr_state.U + mixing_alpha * state_next_raw.U
            v_mixed = (1.0 - mixing_alpha) * curr_state.V + mixing_alpha * state_next_raw.V
            v_mixed = 0.5 * (v_mixed - np.swapaxes(v_mixed, -1, -2))
            curr_state = build_state_fn(u_mixed, v_mixed, lambda_target)

    assert prev_omega is not None
    metrics: dict[str, Any] = {
        "converged": converged,
        "iterations": len(history_res),
        "final_residual": history_res[-1] if history_res else 1.0,
        "total_gemm_calls": total_gemm,
        "total_purify_iterations": total_purify_iter,
        "residual_history": history_res,
    }
    return prev_omega, curr_state, metrics


def solve_homogeneous_torus_purification(
    cluster: RealSpaceTorusCluster,
    params: ModelParameters,
    initial_state: MeanFieldState,
    max_iter: int = 35,
    tol: float = 1e-8,
    accelerator: Literal["picard", "diis", "lbroyden"] = "diis",
    mixing_alpha: float = 0.5,
    lambda_step: float = 0.2,
    diis_history_depth: int = 6,
    lbroyden_history_size: int = 8,
    warm_start: bool = False,
    purify_tol: float = 1e-11,
    purify_max_iter: int = 35,
    flipped_bonds: Sequence[tuple[int, int, int]] | None = None,
    bond_disorder: dict[tuple[int, int, int], float] | None = None,
    site_vacancies: set[int] | None = None,
) -> tuple[np.ndarray, MeanFieldState, dict[str, Any]]:
    """Run homogeneous self-consistent matrix-sign purification on ``cluster``."""

    def _gauge_res(v_tensor: np.ndarray) -> np.ndarray:
        g_res = np.zeros((2, 3), dtype=np.float64)
        for sub in (0, 1):
            v_s = v_tensor[sub]
            for gamma in (1, 2, 3):
                g_res[sub, gamma - 1] = float(np.trace(G_MATRICES[gamma] @ v_s))
        return g_res

    def _build(u_arr: np.ndarray, v_arr: np.ndarray, lam_arr: np.ndarray) -> MeanFieldState:
        return MeanFieldState(U=u_arr, V=v_arr, lambdas=lam_arr)

    def _pack(st: MeanFieldState) -> np.ndarray:
        return np.concatenate([st.U.ravel(), st.V.ravel(), st.lambdas.ravel()])

    def _unpack(vec: np.ndarray) -> MeanFieldState:
        len_u = initial_state.U.size
        len_v = initial_state.V.size
        u_n = vec[:len_u].reshape(initial_state.U.shape)
        v_n = vec[len_u : len_u + len_v].reshape(initial_state.V.shape)
        v_n = 0.5 * (v_n - np.swapaxes(v_n, -1, -2))
        lam_n = vec[len_u + len_v :].reshape(initial_state.lambdas.shape)
        return MeanFieldState(U=u_n, V=v_n, lambdas=lam_n)

    return run_torus_purification_loop(
        cluster=cluster,
        params=params,
        initial_state=initial_state,
        extract_fn=cluster.extract_mean_field_state,
        gauge_res_fn=_gauge_res,
        build_state_fn=_build,
        pack_fn=_pack,
        unpack_fn=_unpack,
        max_iter=max_iter,
        tol=tol,
        accelerator=accelerator,
        mixing_alpha=mixing_alpha,
        lambda_step=lambda_step,
        diis_history_depth=diis_history_depth,
        lbroyden_history_size=lbroyden_history_size,
        warm_start=warm_start,
        purify_tol=purify_tol,
        purify_max_iter=purify_max_iter,
        flipped_bonds=flipped_bonds,
        bond_disorder=bond_disorder,
        site_vacancies=site_vacancies,
    )


def solve_inhomogeneous_torus_purification(
    cluster: RealSpaceTorusCluster,
    params: ModelParameters,
    initial_state: InhomogeneousMeanFieldState,
    max_iter: int = 35,
    tol: float = 1e-8,
    accelerator: Literal["picard", "diis", "lbroyden"] = "diis",
    mixing_alpha: float = 0.5,
    lambda_step: float = 0.2,
    diis_history_depth: int = 6,
    lbroyden_history_size: int = 8,
    warm_start: bool = False,
    purify_tol: float = 1e-11,
    purify_max_iter: int = 35,
    flipped_bonds: Sequence[tuple[int, int, int]] | None = None,
    bond_disorder: dict[tuple[int, int, int], float] | None = None,
    site_vacancies: set[int] | None = None,
) -> tuple[np.ndarray, InhomogeneousMeanFieldState, dict[str, Any]]:
    """Run inhomogeneous self-consistent matrix-sign purification on ``cluster``."""

    def _gauge_res(v_tensor: np.ndarray) -> np.ndarray:
        g_res = np.zeros((cluster.num_cells, 2, 3), dtype=np.float64)
        for c in range(cluster.num_cells):
            for sub in (0, 1):
                v_s = v_tensor[c, sub]
                for gamma in (1, 2, 3):
                    g_res[c, sub, gamma - 1] = float(np.trace(G_MATRICES[gamma] @ v_s))
        return g_res

    def _build(
        u_arr: np.ndarray, v_arr: np.ndarray, lam_arr: np.ndarray
    ) -> InhomogeneousMeanFieldState:
        return InhomogeneousMeanFieldState(U=u_arr, V=v_arr, lambdas=lam_arr)

    return run_torus_purification_loop(
        cluster=cluster,
        params=params,
        initial_state=initial_state,
        extract_fn=cluster.extract_inhomogeneous_state,
        gauge_res_fn=_gauge_res,
        build_state_fn=_build,
        pack_fn=lambda st: st.flatten(),
        unpack_fn=lambda vec: InhomogeneousMeanFieldState.from_flattened(vec, cluster.num_cells),
        max_iter=max_iter,
        tol=tol,
        accelerator=accelerator,
        mixing_alpha=mixing_alpha,
        lambda_step=lambda_step,
        diis_history_depth=diis_history_depth,
        lbroyden_history_size=lbroyden_history_size,
        warm_start=warm_start,
        purify_tol=purify_tol,
        purify_max_iter=purify_max_iter,
        flipped_bonds=flipped_bonds,
        bond_disorder=bond_disorder,
        site_vacancies=site_vacancies,
    )
