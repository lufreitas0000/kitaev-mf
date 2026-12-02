"""Wave 2C (UOW-05 / Q-L2-1): Isolated two-vison binding V(R, L), exact Gutzwiller projection, and oscillatory MZM scaling.

Implements:
1. Exact dual-graph shortest branch-cut construction on ``HoneycombTorus(nx, ny)`` matching
   ``torus_plaquettes`` and ``torus_bonds``.
2. Exact Gutzwiller-projected many-body spin two-vison potential
   ``V_proj(R, L) = E_2v^proj(R, L) - E_0^proj(L)`` at ``h = 0`` up to ``L = 8`` (``N = 128`` spins)
   using deterministic 1D ``yz``-loop holonomy references, ``3 | L`` zero-mode parity pairing, and
   matter-filtered 1-QP repair, with distinct-bitstring local-energy probes plus explicit
   zero-weight neighbor leakage (and exact ``2^N`` spin-energy variance for ``N <= 12``),
   contrasted against unprojected ``scMFT`` ``V_scMFT(R, L)`` (restoring Lieb positivity on
   resonant ``3 | L`` tori).
3. Fixed-null Bayesian plateau vs. linear-string-tension comparison for ``V(R, L)`` (explicitly
   recording the primary fixed null ``sigma_0``, weak-tension sensitivity null ``0.02``, and
   BIC-based Bayes-factor approximation ``exp(Delta_BIC / 2)``) and Lahtinen oscillatory Majorana
   envelope model selection ``omega_MZM / Delta = A |cos(2*pi*R/3 + phi)| exp(-R / xi_M)`` with
   convergence/flux-trapping verification and explicit zero-splitting tracking. Wave-2C chiral
   benchmarks cover ``L <= 15``; the registered ``HC-03`` ``L = 20`` multi-point comparison and
   quantitative ``1/kappa`` scaling law remain unestablished / pending larger-``L`` runs.
4. Exact inhomogeneous Hartree-Fock energy evaluation supporting quenched bond disorder
   ``(1 + delta_b)`` and dilute non-magnetic site vacancies.
"""

from __future__ import annotations

from collections import deque
from collections.abc import Sequence
from dataclasses import dataclass
from math import pi

import numpy as np
from numpy.typing import NDArray

from kitaev_mf.domain.constants import G_MATRICES, N_MATRICES
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.state import EnergyBreakdown, InhomogeneousMeanFieldState, MeanFieldState
from kitaev_mf.services.gutzwiller_projection import (
    _ThoulessStateEvaluator,
    assemble_torus_majorana_matrix,
    build_thouless_data,
    complex_pfaffian,
    exact_wavefunction_from_thouless,
    torus_bonds,
    torus_plaquettes,
    torus_site,
)
from kitaev_mf.services.gutzwiller_stability import exact_energy_variance, holonomy_matched_ref
from kitaev_mf.services.real_space import RealSpaceTorusCluster
from kitaev_mf.services.vortex_pair_scaling import (
    TwoVisonPointResult,
    solve_inhomogeneous_torus_sc,
)

_DISP_RSPACE: tuple[tuple[int, int, int], ...] = ((0, 0, 3), (0, -1, 1), (-1, 0, 2))
KITAEV_ANALYTICAL_VISON_GAP = 0.1536
PANIGRAHI_ADJACENT_PAIR_GAP = 0.263313


@dataclass(frozen=True, slots=True)
class H0ZeroVarianceProbeResult:
    """Explicit h=0 eigenstate / variance diagnostic distinguishing local spread from true variance.

    - ``eloc_probe_std`` is the bitstring-restricted spread of ``E_loc(tau)`` across
      ``n_distinct_probes`` distinct nonzero-weight bitstrings; alone it cannot detect
      Hamiltonian leakage ``<tau'|H|psi>`` into zero-weight bitstrings ``psi(tau') = 0``.
    - ``max_zero_weight_leakage`` records ``max |<tau'|H|psi> / psi(tau)|`` over all zero-weight
      ``y,z``-bond neighbors encountered on the probed configurations.
    - ``exact_variance_per_site_sq`` evaluates exact ``<(H/N)^2> - <H/N>^2`` on ``2^N`` Hilbert
      space whenever ``N <= 12`` (``None`` for larger clusters where exact enumeration is infeasible).
    - ``zero_var_certified`` is ``True`` only when distinct witnesses, zero-weight leakage, and
      (for ``N <= 12``) exact ``2^N`` variance all pass.
    """

    e_loc_mean: float
    eloc_probe_std: float
    n_distinct_probes: int
    n_zero_weight_neighbors: int
    max_zero_weight_leakage: float
    exact_variance_per_site_sq: float | None
    zero_var_certified: bool
    certificate_scope: str


@dataclass(frozen=True, slots=True)
class ProjectedTwoVisonPoint:
    """Side-by-side exact Gutzwiller-projected spin vs. unprojected scMFT two-vison potential at h=0."""

    L: int
    n_sites: int
    resonance_class: str
    separation: int
    n_cut: int
    e0_proj: float
    e2v_proj: float
    v_proj: float
    bc_0_proj: tuple[int, int]
    bc_2v_proj: tuple[int, int]
    qp_exc_2v: int
    cond_2v: float
    zero_var_probe_std: float
    n_zero_var_probes: int
    e0_scmft: float
    e2v_scmft: float
    v_scmft: float
    parity_shift_v: float
    max_zero_weight_leakage: float = 0.0
    exact_variance_per_site_sq: float | None = None
    zero_var_certified: bool = False


@dataclass(frozen=True, slots=True)
class DeconfinementComparisonResult:
    """BIC comparison of a flat plateau V_inf against a specific fixed string-tension null sigma_0.

    Note (``W5-06``):
    - ``delta_bic_deconf_over_conf`` tests ``M1: V = V_inf`` specifically against the fixed linear
      tension null ``M0: V = sigma_conf_null * N_cut + V0`` (named in ``null_model_description``),
      not against all positive tensions; ``delta_bic_vs_sensitivity_null`` records the same test
      against a weak positive tension ``sigma_sensitivity_null`` (default ``0.02``).
    - ``bayes_factor_10_bic_approx`` (aliased by ``bayes_factor_10`` for backward compatibility) is
      the Kass-Raftery BIC-based Bayes-factor approximation ``exp(Delta_BIC / 2)``, not an exact
      marginal-likelihood Bayes factor.
    """

    n_points: int
    sigma_conf_null: float
    v_inf_plateau: float
    delta_v_extracted: float
    delta_v_rel_err_vs_kitaev: float
    sigma_eff_unconstrained: float
    rss_conf: float
    rss_deconf: float
    delta_bic_deconf_over_conf: float
    delta_aicc_deconf_over_conf: float
    bayes_factor_10: float
    asymptotic_flatness: float
    null_model_description: str = ""
    bayes_factor_10_bic_approx: float = 1.0
    sigma_sensitivity_null: float = 0.02
    delta_bic_vs_sensitivity_null: float = 0.0
    rules_out_primary_null: bool = False
    rules_out_sensitivity_null: bool = False


@dataclass(frozen=True, slots=True)
class OscillatoryMZMComparisonResult:
    """Oscillatory Majorana envelope |cos(k_K R + phi)| exp(-R/xi_M) model selection and holdouts.

    Records sampled size range ``[l_min, l_max]``, explicit dropped exact-zero splitting counts
    (``n_zero_splitting_dropped``, ``has_dropped_zero_splittings``), and input convergence /
    flux-trapping verification status (``W5-05``).
    """

    kappa_static: float
    n_points: int
    k_intervalley: float
    xi_osc_linear: float
    phi_osc_linear: float
    alpha_osc_linear: float
    rss_mono_exp: float
    rss_osc_exp: float
    rss_osc_pow: float
    delta_bic_osc_exp_vs_mono_exp: float
    delta_aicc_osc_exp_vs_mono_exp: float
    delta_bic_osc_exp_vs_osc_pow_linear: float
    xi_osc_log: float
    alpha_osc_log: float
    delta_bic_osc_exp_vs_osc_pow_log: float
    delta_aicc_osc_exp_vs_osc_pow_log: float
    leave_lmin_rel_err_osc: float
    leave_lmax_rel_err_osc: float
    leave_lmin_rel_err_mono: float
    leave_lmax_rel_err_mono: float
    l_min: int = 0
    l_max: int = 0
    n_zero_splitting_dropped: int = 0
    has_dropped_zero_splittings: bool = False
    all_inputs_converged_and_trapped: bool = True


def build_torus_dual_cut(
    nx: int,
    ny: int,
    p1: tuple[int, int],
    p2: tuple[int, int],
) -> list[tuple[int, int, str]]:
    """Construct minimal-length dual-lattice branch cut on ``HoneycombTorus(nx, ny)``."""
    src = (p1[0] % nx, p1[1] % ny)
    dst = (p2[0] % nx, p2[1] % ny)
    if src == dst:
        return []

    edge_to_key: dict[frozenset[int], tuple[int, int, str]] = {}
    for x in range(nx):
        for y in range(ny):
            sa = torus_site(nx, ny, x, y, 0)
            edge_to_key[frozenset((sa, torus_site(nx, ny, x, y, 1)))] = (x, y, "z")
            edge_to_key[frozenset((sa, torus_site(nx, ny, x + 1, y, 1)))] = (x, y, "x")
            edge_to_key[frozenset((sa, torus_site(nx, ny, x, y + 1, 1)))] = (x, y, "y")

    bond_to_plaqs: dict[tuple[int, int, str], list[tuple[int, int]]] = {}
    for idx_p, fac in enumerate(torus_plaquettes(nx, ny)):
        coord = divmod(idx_p, ny)
        sites = [s for s, _ in fac]
        for k in range(6):
            bkey = edge_to_key[frozenset((sites[k], sites[(k + 1) % 6]))]
            bond_to_plaqs.setdefault(bkey, []).append(coord)

    adj: dict[tuple[int, int], list[tuple[tuple[int, int], tuple[int, int, str]]]] = {
        (x, y): [] for x in range(nx) for y in range(ny)
    }
    for bkey, pls in bond_to_plaqs.items():
        adj[pls[0]].append((pls[1], bkey))
        adj[pls[1]].append((pls[0], bkey))

    visited = {src}
    queue: deque[tuple[tuple[int, int], list[tuple[int, int, str]]]] = deque([(src, [])])
    while queue:
        curr, path = queue.popleft()
        if curr == dst:
            return path
        for nbr, bkey in adj[curr]:
            if nbr not in visited:
                visited.add(nbr)
                queue.append((nbr, [*path, bkey]))
    raise RuntimeError(f"Dual graph disconnected between {src} and {dst} on ({nx}, {ny}).")


def probe_h0_zero_variance(
    nx: int,
    ny: int,
    ref: NDArray[np.int8],
    z_eff: NDArray[np.complex128],
    *,
    n_probes: int = 4,
    seed: int = 202605,
    check_zero_weight_leakage: bool = True,
) -> H0ZeroVarianceProbeResult:
    """Evaluate h=0 Kitaev local energy, zero-weight neighbor leakage, and exact variance (``N<=12``).

    Explicitly separates bitstring-restricted local-energy spread (``eloc_probe_std``) from true
    spin-energy variance by auditing Hamiltonian action ``<tau'|H|psi>`` into zero-weight
    ``y,z``-bond neighbors (``psi(tau') = 0``), deduplicating distinct probes, and computing exact
    ``<(H/N)^2> - <H/N>^2`` on ``2^N`` Hilbert space whenever ``N <= 12`` (``W5-02``).
    """
    n_sites = 2 * nx * ny
    bonds = torus_bonds(nx, ny)
    ev = _ThoulessStateEvaluator(ref, z_eff)
    checked_zero_nbrs: set[bytes] = set()
    max_leak = 0.0

    def _leakage_at_zero_nbr(tau_nbr: NDArray[np.int8], pf_scale: float) -> float:
        sx_n = np.where(tau_nbr == 1, 1.0, -1.0)
        ph_y_n = np.where(tau_nbr == 1, 1.0j, -1.0j)
        pf_nbr = ev.amplitude(tau_nbr)
        h_psi_nbr = 0.0 + 0.0j
        for u2, v2, ax2 in bonds:
            if ax2 == "x":
                h_psi_nbr -= (sx_n[u2] * sx_n[v2]) * pf_nbr
            else:
                t_back = tau_nbr.copy()
                t_back[u2] = 1 - t_back[u2]
                t_back[v2] = 1 - t_back[v2]
                amp_back = ev.amplitude(t_back)
                h_psi_nbr -= amp_back if ax2 == "z" else (ph_y_n[u2] * ph_y_n[v2]) * amp_back
        return float(abs(h_psi_nbr) / max(pf_scale, 1e-30))

    def _eloc(tau: NDArray[np.int8]) -> float:
        nonlocal max_leak
        act = [s for s in range(n_sites) if int(tau[s]) != int(ref[s])]
        pm = {s: idx_a for idx_a, s in enumerate(act)}
        j_idx = [m for s in act for m in (2 * s, 2 * s + 1)]
        if act:
            sub = z_eff[np.ix_(j_idx, j_idx)]
            z_inv: NDArray[np.complex128] | None = np.linalg.inv(sub)
            pf_val = complex_pfaffian(sub)
        else:
            z_inv = None
            pf_val = 1.0 + 0.0j
        sx = np.where(tau == 1, 1.0, -1.0)
        ph_y = np.where(tau == 1, 1.0j, -1.0j)
        ek = 0.0
        for u, v, ax in bonds:
            if ax == "x":
                ek -= float(sx[u] * sx[v])
            else:
                r2 = ev.two_flip_ratio_with_inv(act, pm, j_idx, z_inv, pf_val, u, v)
                ek -= float(r2.real if ax == "z" else (ph_y[u] * ph_y[v] * r2).real)
                if check_zero_weight_leakage and abs(r2) <= 1e-10:
                    tau_nbr = tau.copy()
                    tau_nbr[u] = 1 - tau_nbr[u]
                    tau_nbr[v] = 1 - tau_nbr[v]
                    nbr_key = tau_nbr.tobytes()
                    if nbr_key not in checked_zero_nbrs:
                        checked_zero_nbrs.add(nbr_key)
                        max_leak = max(max_leak, _leakage_at_zero_nbr(tau_nbr, abs(pf_val)))
        return ek

    seen_taus: set[bytes] = {ref.tobytes()}
    vals = [_eloc(ref)]
    if n_probes > 1:
        rng = np.random.default_rng(seed)
        yz_bonds = [(u, v) for u, v, ax in bonds if ax != "x"]
        attempts = 0
        while len(vals) < n_probes and attempts < 8 * n_probes:
            attempts += 1
            tau = ref.copy()
            for _ in range(2):
                u, v = yz_bonds[int(rng.integers(0, len(yz_bonds)))]
                tau[u] = 1 - tau[u]
                tau[v] = 1 - tau[v]
            tkey = tau.tobytes()
            if tkey in seen_taus:
                continue
            if abs(ev.amplitude(tau)) > 1e-7:
                seen_taus.add(tkey)
                vals.append(_eloc(tau))

    arr = np.asarray(vals, dtype=np.float64)
    eloc_mean = float(np.mean(arr))
    eloc_std = float(np.std(arr))
    n_distinct = int(arr.size)

    exact_var: float | None = None
    if check_zero_weight_leakage and n_sites <= 12:
        psi = exact_wavefunction_from_thouless(ref, z_eff)
        if psi is not None:
            exact_var = exact_energy_variance(nx, ny, 0.0, psi)

    if exact_var is not None:
        certified = bool(
            n_distinct >= 1 and eloc_std <= 1e-10 and max_leak <= 1e-10 and exact_var <= 1e-12
        )
        scope = "exact_2n_variance_and_leakage"
    else:
        certified = bool(
            check_zero_weight_leakage
            and n_distinct >= 2
            and eloc_std <= 1e-10
            and max_leak <= 1e-10
        )
        scope = "probed_eloc_and_zero_weight_neighbor_leakage"

    return H0ZeroVarianceProbeResult(
        e_loc_mean=eloc_mean,
        eloc_probe_std=eloc_std,
        n_distinct_probes=n_distinct,
        n_zero_weight_neighbors=len(checked_zero_nbrs),
        max_zero_weight_leakage=max_leak,
        exact_variance_per_site_sq=exact_var,
        zero_var_certified=certified,
        certificate_scope=scope,
    )


def _exact_h0_eloc_with_zero_var_probes(
    nx: int,
    ny: int,
    ref: NDArray[np.int8],
    z_eff: NDArray[np.complex128],
    *,
    n_probes: int = 4,
    seed: int = 202605,
    check_zero_weight_leakage: bool = True,
) -> tuple[float, float, int]:
    """Backward-compatible wrapper returning ``(e_loc_mean, eloc_probe_std, n_distinct_probes)``."""
    probe = probe_h0_zero_variance(
        nx,
        ny,
        ref,
        z_eff,
        n_probes=n_probes,
        seed=seed,
        check_zero_weight_leakage=check_zero_weight_leakage,
    )
    return probe.e_loc_mean, probe.eloc_probe_std, probe.n_distinct_probes


def _solve_exact_projected_sector_h0(
    L: int,
    state_h0: MeanFieldState,
    flipped_bonds: Sequence[tuple[int, int, str]],
    *,
    n_zero_var_probes: int = 4,
    seed: int = 202605,
) -> tuple[float, tuple[int, int], int, float, H0ZeroVarianceProbeResult]:
    """Find true ground topological twist & exact Zero-Variance projected spin energy at h=0."""
    n_sites = 2 * L * L
    params0 = ModelParameters(K=-1.0)
    twists: tuple[tuple[int, int], ...] = ((-1, -1), (-1, 1), (1, -1), (1, 1))
    best: (
        tuple[float, tuple[int, int], int, float, NDArray[np.int8], NDArray[np.complex128]] | None
    ) = None

    for excite_qp in (False, True):
        for bc in twists:
            a_mat = assemble_torus_majorana_matrix(
                L, L, params0, state_h0, bc_twist=bc, flipped_bonds=flipped_bonds
            )
            det_ref = holonomy_matched_ref(L, L, bc, flipped_bonds)
            tdata = build_thouless_data(
                a_mat,
                n_sites,
                excite_lowest_qp=excite_qp,
                candidate_refs=(det_ref,),
                allow_zero_mode=True,
            )
            if tdata is None:
                continue
            ref, z_eff, cond = tdata
            e_ref = probe_h0_zero_variance(
                L, L, ref, z_eff, n_probes=1, check_zero_weight_leakage=False
            ).e_loc_mean
            if (
                best is None
                or e_ref < best[0] - 1e-12
                or (abs(e_ref - best[0]) <= 1e-12 and cond < best[3])
            ):
                best = (e_ref, bc, 1 if excite_qp else 0, cond, ref, z_eff)
        if best is not None and not excite_qp:
            break

    if best is None:
        raise RuntimeError(f"No parity-admissible projected sector found on L={L}.")
    _, bc_sel, qp_exc, cond_sel, ref_sel, z_sel = best
    probe = probe_h0_zero_variance(L, L, ref_sel, z_sel, n_probes=n_zero_var_probes, seed=seed)
    return probe.e_loc_mean, bc_sel, qp_exc, cond_sel, probe


def evaluate_exact_projected_two_vison_h0(
    L: int,
    r_sep: int,
    state_h0: MeanFieldState,
    *,
    n_zero_var_probes: int = 4,
    e0_proj_cache: dict[int, tuple[float, tuple[int, int]]] | None = None,
    e0_scmft_cache: dict[int, tuple[float, InhomogeneousMeanFieldState]] | None = None,
    seed: int = 202605,
) -> ProjectedTwoVisonPoint:
    """Compare exact Zero-Variance Gutzwiller ``V_proj(R, L)`` against unprojected ``V_scMFT(R, L)``."""
    if e0_proj_cache is not None and L in e0_proj_cache:
        e0_p, bc0_p = e0_proj_cache[L]
    else:
        e0_p, bc0_p, _, _, _ = _solve_exact_projected_sector_h0(
            L, state_h0, (), n_zero_var_probes=max(2, n_zero_var_probes), seed=seed
        )
        if e0_proj_cache is not None:
            e0_proj_cache[L] = (e0_p, bc0_p)

    cut_proj = build_torus_dual_cut(L, L, (0, 0), (r_sep % L, 0))
    e2v_p, bc2v_p, qp_exc, cond_2v, probe = _solve_exact_projected_sector_h0(
        L, state_h0, cut_proj, n_zero_var_probes=n_zero_var_probes, seed=seed + 17 * r_sep
    )

    cluster = RealSpaceTorusCluster(L)
    params0 = ModelParameters(K=-1.0)
    pure_in = InhomogeneousMeanFieldState.from_pure_kitaev(cluster.num_cells)
    if e0_scmft_cache is not None and L in e0_scmft_cache:
        e0_mf, st_clean = e0_scmft_cache[L]
    else:
        _, st_clean, _, e0_mf, _ = solve_inhomogeneous_torus_sc(
            cluster, params0, pure_in, reference_clean_state=pure_in, tol=1e-12
        )
        if e0_scmft_cache is not None:
            e0_scmft_cache[L] = (e0_mf, st_clean)

    cut_mf = cluster.generate_vortex_pair_cut((0, 0), (r_sep % L, 0))
    u_new = st_clean.U.copy()
    for m1, m2, b_idx in cut_mf:
        u_new[m1 + L * m2, b_idx] = -u_new[m1 + L * m2, b_idx]
    seed_2v = InhomogeneousMeanFieldState(
        U=u_new, V=st_clean.V.copy(), lambdas=st_clean.lambdas.copy()
    )
    _, _, _, e2v_mf, _ = solve_inhomogeneous_torus_sc(
        cluster, params0, seed_2v, reference_clean_state=pure_in, tol=1e-12
    )

    v_proj = e2v_p - e0_p
    v_mf = e2v_mf - e0_mf
    return ProjectedTwoVisonPoint(
        L=L,
        n_sites=2 * L * L,
        resonance_class="3|L" if L % 3 == 0 else "3!|L",
        separation=r_sep,
        n_cut=len(cut_proj),
        e0_proj=e0_p,
        e2v_proj=e2v_p,
        v_proj=v_proj,
        bc_0_proj=bc0_p,
        bc_2v_proj=bc2v_p,
        qp_exc_2v=qp_exc,
        cond_2v=cond_2v,
        zero_var_probe_std=probe.eloc_probe_std,
        n_zero_var_probes=probe.n_distinct_probes,
        e0_scmft=e0_mf,
        e2v_scmft=e2v_mf,
        v_scmft=v_mf,
        parity_shift_v=v_proj - v_mf,
        max_zero_weight_leakage=probe.max_zero_weight_leakage,
        exact_variance_per_site_sq=probe.exact_variance_per_site_sq,
        zero_var_certified=probe.zero_var_certified,
    )


def evaluate_deconfinement_vs_confinement(
    separations: Sequence[float],
    n_cuts: Sequence[float],
    v_pairs: Sequence[float],
    *,
    sigma_conf_null: float = 0.20,
    sigma_sensitivity_null: float = 0.02,
    analytical_delta_v: float = KITAEV_ANALYTICAL_VISON_GAP,
) -> DeconfinementComparisonResult:
    """Compare flat plateau M1 against a fixed linear string-tension null M0 (``W5-06``).

    Explicitly records which fixed string tension ``sigma_conf_null`` is tested (default ``0.20``),
    computes sensitivity against a weak positive tension ``sigma_sensitivity_null`` (default ``0.02``),
    and labels ``exp(Delta_BIC / 2)`` as a Kass-Raftery BIC-based Bayes-factor approximation.
    Physical deconfinement of ``h = 0`` Kitaev visons is anchored in Kitaev's exact static-flux
    solution rather than a small-``L`` 4-point plateau score alone.
    """
    r_arr = np.asarray(separations, dtype=np.float64)
    c_arr = np.asarray(n_cuts, dtype=np.float64)
    v_arr = np.asarray(v_pairs, dtype=np.float64)
    n = int(v_arr.size)
    if n < 3 or r_arr.size != n or c_arr.size != n:
        raise ValueError("Deconfinement comparison requires >= 3 matched finite points.")
    if not (
        np.all(np.isfinite(r_arr)) and np.all(np.isfinite(c_arr)) and np.all(np.isfinite(v_arr))
    ):
        raise ValueError("Deconfinement comparison inputs must be finite.")

    # M0 (k=1 free intercept V0, fixed confining tension sigma_conf_null): V = sigma_0 * N_cut + V0
    v0_conf = float(np.mean(v_arr - sigma_conf_null * c_arr))
    rss_conf = float(np.sum((v_arr - (sigma_conf_null * c_arr + v0_conf)) ** 2))

    # M1 (k=1 free plateau V_inf): V = V_inf
    v_inf = float(np.mean(v_arr))
    rss_deconf = float(np.sum((v_arr - v_inf) ** 2))

    # Equal parameter count (k_eff = 2 including noise variance): Delta_BIC == Delta_AICc
    delta_bic = float(n * np.log(max(rss_conf, 1e-30) / max(rss_deconf, 1e-30)))
    delta_aicc = delta_bic
    bf10_bic_approx = float(np.exp(min(0.5 * delta_bic, 500.0)))

    # Sensitivity check against weak positive string tension (e.g. sigma_0 = 0.02)
    v0_sens = float(np.mean(v_arr - sigma_sensitivity_null * c_arr))
    rss_sens = float(np.sum((v_arr - (sigma_sensitivity_null * c_arr + v0_sens)) ** 2))
    delta_bic_sens = float(n * np.log(max(rss_sens, 1e-30) / max(rss_deconf, 1e-30)))

    # Unconstrained linear slope sigma_eff = Cov(N_cut, V) / Var(N_cut)
    c_centered = c_arr - float(np.mean(c_arr))
    denom_c = float(np.dot(c_centered, c_centered))
    sigma_eff = float(np.dot(c_centered, v_arr - v_inf) / denom_c) if denom_c > 1e-24 else 0.0

    order = np.argsort(r_arr)
    v_sorted = v_arr[order]
    flatness = float(abs(v_sorted[-1] - v_sorted[-2]) / max(abs(v_sorted[-1]), 1e-12))
    delta_v = 0.5 * v_inf
    rel_err = abs(delta_v - analytical_delta_v) / analytical_delta_v
    return DeconfinementComparisonResult(
        n_points=n,
        sigma_conf_null=float(sigma_conf_null),
        v_inf_plateau=v_inf,
        delta_v_extracted=delta_v,
        delta_v_rel_err_vs_kitaev=rel_err,
        sigma_eff_unconstrained=sigma_eff,
        rss_conf=rss_conf,
        rss_deconf=rss_deconf,
        delta_bic_deconf_over_conf=delta_bic,
        delta_aicc_deconf_over_conf=delta_aicc,
        bayes_factor_10=bf10_bic_approx,
        asymptotic_flatness=flatness,
        null_model_description=f"fixed_linear_tension_sigma0={sigma_conf_null:.4g}",
        bayes_factor_10_bic_approx=bf10_bic_approx,
        sigma_sensitivity_null=float(sigma_sensitivity_null),
        delta_bic_vs_sensitivity_null=delta_bic_sens,
        rules_out_primary_null=bool(delta_bic > 10.0),
        rules_out_sensitivity_null=bool(delta_bic_sens > 10.0),
    )


def _fit_monotone_exp_linear(
    r: NDArray[np.float64], y: NDArray[np.float64]
) -> tuple[float, float, float]:
    best = (float("inf"), 0.0, 1.0)
    for xi in np.linspace(0.3, 20.0, 600):
        phi = np.exp(-r / xi)
        denom = float(np.dot(phi, phi))
        if denom <= 1e-30:
            continue
        amp = float(np.dot(phi, y) / denom)
        rss = float(np.sum((y - amp * phi) ** 2))
        if rss < best[0]:
            best = (rss, amp, float(xi))
    return best[1], best[2], best[0]


def _fit_oscillatory_linear(
    r: NDArray[np.float64],
    y: NDArray[np.float64],
    *,
    k_val: float,
    decay: str,
) -> tuple[float, float, float, float]:
    """Fit ``A * |cos(k R + phi)| * env(R; p)`` in linear amplitude space via profile least squares."""
    phi_grid = np.linspace(0.0, pi, 90, endpoint=False)
    p_grid = np.linspace(0.3, 15.0, 220) if decay == "exp" else np.linspace(0.2, 7.0, 220)
    best = (float("inf"), 0.0, 1.0, 0.0)
    for phi in phi_grid:
        osc = np.abs(np.cos(k_val * r + phi))
        for p in p_grid:
            env = np.exp(-r / p) if decay == "exp" else r ** (-p)
            basis = osc * env
            denom = float(np.dot(basis, basis))
            if denom <= 1e-30:
                continue
            amp = float(np.dot(basis, y) / denom)
            rss = float(np.sum((y - amp * basis) ** 2))
            if rss < best[0]:
                best = (rss, amp, float(p), float(phi))
    # Local refinement around optimum
    p_opt, phi_opt = best[2], best[3]
    for phi in np.linspace(phi_opt - pi / 60.0, phi_opt + pi / 60.0, 31):
        osc = np.abs(np.cos(k_val * r + phi))
        for p in np.linspace(max(0.15, p_opt * 0.88), p_opt * 1.12, 41):
            env = np.exp(-r / p) if decay == "exp" else r ** (-p)
            basis = osc * env
            denom = float(np.dot(basis, basis))
            if denom <= 1e-30:
                continue
            amp = float(np.dot(basis, y) / denom)
            rss = float(np.sum((y - amp * basis) ** 2))
            if rss < best[0]:
                best = (rss, amp, float(p), float(phi % pi))
    return best[1], best[2], best[3], best[0]


def _fit_oscillatory_log(
    r: NDArray[np.float64],
    y: NDArray[np.float64],
    *,
    k_val: float,
    decay: str,
) -> tuple[float, float, float]:
    """Fit ``log(y) = c + log(|cos(k R + phi)| + eps) - R/xi`` (or ``-alpha log R``) for multi-decade tail."""
    log_y = np.log(np.maximum(y, 1e-15))
    x_reg = -r if decay == "exp" else -np.log(r)
    x_c = x_reg - float(np.mean(x_reg))
    denom = float(np.dot(x_c, x_c))
    best = (float("inf"), 1.0, 0.0)
    for phi in np.linspace(0.0, pi, 180, endpoint=False):
        osc = np.abs(np.cos(k_val * r + phi))
        if float(np.min(osc)) < 1e-3:
            continue
        target = log_y - np.log(osc)
        t_c = target - float(np.mean(target))
        slope = float(np.dot(x_c, t_c) / denom) if denom > 1e-30 else 0.0
        if slope <= 1e-6:
            continue
        intercept = float(np.mean(target)) - slope * float(np.mean(x_reg))
        pred = intercept + slope * x_reg
        rss = float(np.sum((target - pred) ** 2))
        if rss < best[0]:
            param = (1.0 / slope) if decay == "exp" else slope
            best = (rss, float(param), float(phi))
    return best[1], best[2], best[0]


def compare_oscillatory_mzm_scaling(
    rows: Sequence[TwoVisonPointResult],
    *,
    k_intervalley: float = 2.0 * pi / 3.0,
    require_converged_trapped: bool = True,
    max_gauge_tol: float = 1e-8,
    min_pfaffian_wp: float = 1.0 - 1e-6,
    allow_zero_splitting_drops: bool = True,
) -> OscillatoryMZMComparisonResult:
    """Evaluate Lahtinen oscillatory Majorana envelope vs. monotone and power-law nulls (HC-03).

    Verifies solver convergence, two-vison flux trapping (``defect_count == 2``,
    ``|W_p^Pf| >= min_pfaffian_wp``), and KKT gauge neutrality (``max_gauge_residual <= max_gauge_tol``)
    before scoring, and explicitly records dropped exact-zero splittings rather than silently
    discarding them (``W5-05``). Note: Wave-2C datasets span ``L <= 15``; the registered ``HC-03``
    ``L = 20`` comparison and quantitative ``1/kappa`` scaling remain pending larger-``L`` sweeps.
    """
    r_ge2 = [row for row in rows if row.separation >= 2]
    n_unconverged = sum(1 for row in r_ge2 if not row.converged)
    n_untrapped = sum(
        1
        for row in r_ge2
        if row.defect_count != 2
        or not np.isfinite(row.min_abs_pfaffian_wp)
        or row.min_abs_pfaffian_wp < min_pfaffian_wp
    )
    n_gauge_bad = sum(
        1
        for row in r_ge2
        if not np.isfinite(row.max_gauge_residual) or row.max_gauge_residual > max_gauge_tol
    )
    all_ok = n_unconverged == 0 and n_untrapped == 0 and n_gauge_bad == 0
    if require_converged_trapped and not all_ok:
        raise ValueError(
            "Oscillatory MZM scoring rejected unverified input rows "
            f"(unconverged={n_unconverged}, untrapped_or_flux_drift={n_untrapped}, "
            f"gauge_residual_exceeded={n_gauge_bad})."
        )
    if any(not np.isfinite(row.omega_over_delta) or row.omega_over_delta < 0.0 for row in r_ge2):
        raise ValueError("Oscillatory MZM scoring requires finite non-negative omega_over_delta.")

    zero_rows = [row for row in r_ge2 if row.omega_over_delta == 0.0]
    n_zero_dropped = len(zero_rows)
    if n_zero_dropped > 0 and not allow_zero_splitting_drops:
        raise ValueError(
            f"Encountered {n_zero_dropped} exact-zero splitting row(s) at R >= 2 "
            "(set allow_zero_splitting_drops=True to drop and record explicitly)."
        )

    valid = [row for row in r_ge2 if row.omega_over_delta > 0.0]
    if len(valid) < 6:
        raise ValueError(
            f"Oscillatory MZM model selection requires >= 6 valid positive points, got {len(valid)}"
        )
    r = np.array([float(row.separation) for row in valid], dtype=np.float64)
    y = np.array([row.omega_over_delta for row in valid], dtype=np.float64)
    ls = np.array([row.L for row in valid], dtype=np.int64)
    l_min, l_max = int(np.min(ls)), int(np.max(ls))
    if l_min == l_max:
        raise ValueError(
            f"Two-sided leave-L holdout requires >= 2 distinct torus sizes, got only L={l_min}."
        )
    n = int(r.size)

    _, _, rss_mono = _fit_monotone_exp_linear(r, y)
    _, xi_lin, phi_lin, rss_osc_e = _fit_oscillatory_linear(r, y, k_val=k_intervalley, decay="exp")
    _, alpha_lin, _, rss_osc_p = _fit_oscillatory_linear(r, y, k_val=k_intervalley, decay="pow")

    # k_mono = 3 (amp, xi, sigma), k_osc = 4 (amp, xi, phi, sigma) with fixed Dirac k_K = 2*pi/3
    def _bic(rss: float, k_p: int) -> float:
        return float(n * np.log(max(rss, 1e-30) / float(n)) + k_p * np.log(float(n)))

    def _aicc(rss: float, k_p: int) -> float:
        aic = float(n * np.log(max(rss, 1e-30) / float(n)) + 2.0 * k_p)
        return aic + (2.0 * k_p * (k_p + 1.0)) / max(float(n - k_p - 1), 1.0)

    dbic_osc_mono = _bic(rss_mono, 3) - _bic(rss_osc_e, 4)
    daicc_osc_mono = _aicc(rss_mono, 3) - _aicc(rss_osc_e, 4)
    dbic_osc_pow_lin = _bic(rss_osc_p, 4) - _bic(rss_osc_e, 4)

    xi_log, _, rss_log_e = _fit_oscillatory_log(r, y, k_val=k_intervalley, decay="exp")
    alpha_log, _, rss_log_p = _fit_oscillatory_log(r, y, k_val=k_intervalley, decay="pow")
    dbic_log = _bic(rss_log_p, 4) - _bic(rss_log_e, 4)
    daicc_log = _aicc(rss_log_p, 4) - _aicc(rss_log_e, 4)

    def _holdout(mask_train: NDArray[np.bool_], use_osc: bool) -> float:
        r_tr, y_tr = r[mask_train], y[mask_train]
        r_te, y_te = r[~mask_train], y[~mask_train]
        if use_osc:
            a_h, x_h, ph_h, _ = _fit_oscillatory_linear(
                r_tr, y_tr, k_val=k_intervalley, decay="exp"
            )
            pred = a_h * np.abs(np.cos(k_intervalley * r_te + ph_h)) * np.exp(-r_te / x_h)
        else:
            a_h, x_h, _ = _fit_monotone_exp_linear(r_tr, y_tr)
            pred = a_h * np.exp(-r_te / x_h)
        return float(np.linalg.norm(pred - y_te) / max(float(np.linalg.norm(y_te)), 1e-15))

    return OscillatoryMZMComparisonResult(
        kappa_static=float(valid[0].kappa_static),
        n_points=n,
        k_intervalley=float(k_intervalley),
        xi_osc_linear=xi_lin,
        phi_osc_linear=phi_lin,
        alpha_osc_linear=alpha_lin,
        rss_mono_exp=rss_mono,
        rss_osc_exp=rss_osc_e,
        rss_osc_pow=rss_osc_p,
        delta_bic_osc_exp_vs_mono_exp=dbic_osc_mono,
        delta_aicc_osc_exp_vs_mono_exp=daicc_osc_mono,
        delta_bic_osc_exp_vs_osc_pow_linear=dbic_osc_pow_lin,
        xi_osc_log=xi_log,
        alpha_osc_log=alpha_log,
        delta_bic_osc_exp_vs_osc_pow_log=dbic_log,
        delta_aicc_osc_exp_vs_osc_pow_log=daicc_log,
        leave_lmin_rel_err_osc=_holdout(ls != l_min, True),
        leave_lmax_rel_err_osc=_holdout(ls != l_max, True),
        leave_lmin_rel_err_mono=_holdout(ls != l_min, False),
        leave_lmax_rel_err_mono=_holdout(ls != l_max, False),
        l_min=l_min,
        l_max=l_max,
        n_zero_splitting_dropped=n_zero_dropped,
        has_dropped_zero_splittings=bool(n_zero_dropped > 0),
        all_inputs_converged_and_trapped=all_ok,
    )


def compute_inhomogeneous_disordered_energy(
    state: InhomogeneousMeanFieldState,
    L: int,
    params: ModelParameters,
    *,
    bond_disorder: dict[tuple[int, int, int], float] | None = None,
    site_vacancies: set[int] | Sequence[int] | None = None,
) -> EnergyBreakdown:
    """Evaluate exact inhomogeneous Hartree-Fock energy ``E_MF^G`` with bond disorder and vacancies."""
    nc = L * L
    vac_set = set(site_vacancies) if site_vacancies is not None else set()
    dis_map = bond_disorder if bond_disorder is not None else {}

    moments = np.zeros((nc, 2, 3), dtype=np.float64)
    gauge_res = np.zeros((nc, 2, 3), dtype=np.float64)
    active_mask = np.ones((nc, 2), dtype=bool)
    for m2 in range(L):
        for m1 in range(L):
            c = m1 + L * m2
            for sub in (0, 1):
                s = 2 * c + sub
                if s in vac_set:
                    active_mask[c, sub] = False
                    continue
                v_s = state.V[c, sub]
                for a in (1, 2, 3):
                    moments[c, sub, a - 1] = float(np.sum(v_s * N_MATRICES[a]))
                    gauge_res[c, sub, a - 1] = float(np.sum(G_MATRICES[a] * v_s.T))

    e_exchange = 0.0
    active_bonds = 0
    for b_idx, (d1, d2, gamma) in enumerate(_DISP_RSPACE):
        j_mat = params.exchange_matrix(gamma)
        u_b = state.U[:, b_idx, :, :]
        for m2 in range(L):
            m2_b = (m2 + d2) % L
            for m1 in range(L):
                c_a = m1 + L * m2
                c_b = ((m1 + d1) % L) + L * m2_b
                if (not active_mask[c_a, 0]) or (not active_mask[c_b, 1]):
                    continue
                active_bonds += 1
                factor = 1.0 + dis_map.get((m1, m2, b_idx), 0.0)
                u_loc = u_b[c_a]
                for a in (1, 2, 3):
                    for b in (1, 2, 3):
                        j_val = float(j_mat[a - 1, b - 1])
                        if j_val == 0.0:
                            continue
                        contract = float(np.sum(N_MATRICES[a] * (u_loc @ N_MATRICES[b] @ u_loc.T)))
                        e_exchange += (
                            factor
                            * j_val
                            * (
                                0.25 * moments[c_a, 0, a - 1] * moments[c_b, 1, b - 1]
                                - 0.5 * contract
                            )
                        )

    h_vec = params.h_vec
    e_field = -0.5 * float(np.sum(moments * h_vec[None, None, :]))
    e_multiplier = -0.25 * float(np.sum(gauge_res * state.lambdas * active_mask[:, :, None]))
    e_total = e_exchange + e_field + e_multiplier
    return EnergyBreakdown(
        E_exchange=float(e_exchange),
        E_field=float(e_field),
        E_multiplier=float(e_multiplier),
        E_total=float(e_total),
        num_bonds=active_bonds,
        num_cells=nc,
        num_sites=int(np.sum(active_mask)),
    )


__all__ = [
    "KITAEV_ANALYTICAL_VISON_GAP",
    "PANIGRAHI_ADJACENT_PAIR_GAP",
    "DeconfinementComparisonResult",
    "H0ZeroVarianceProbeResult",
    "OscillatoryMZMComparisonResult",
    "ProjectedTwoVisonPoint",
    "build_torus_dual_cut",
    "compare_oscillatory_mzm_scaling",
    "compute_inhomogeneous_disordered_energy",
    "evaluate_deconfinement_vs_confinement",
    "evaluate_exact_projected_two_vison_h0",
    "probe_h0_zero_variance",
]
