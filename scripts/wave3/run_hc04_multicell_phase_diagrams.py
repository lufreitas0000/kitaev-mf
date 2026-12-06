#!/usr/bin/env python3
"""Track F3B-02 deterministic ACID benchmark generator for HC-04 multi-cell phase diagrams.

Run with ``OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`` after committing clean code so every
exported ``.dat`` + ``.meta.json`` pair carries ``git_dirty: false`` and exact SHA-256 provenance.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np

from kitaev_mf.domain.lattice import (
    make_honeycomb_2site,
    make_honeycomb_4site_rectangular,
    make_honeycomb_6site_sqrt3,
    make_honeycomb_supercell,
)
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.multicell_phase_diagram import (
    BranchSolveRecord,
    MultiCellPointResult,
    solve_multicell_competition,
)
from kitaev_mf.services.phase_stability import (
    analyze_polarized_stability,
    scan_rpa_brillouin_zone,
    verify_klein_duality_invariance,
)
from kitaev_mf.services.solver import solve_self_consistent_mean_field
from scripts.wave3._common_hc04 import fmt_opt, write_acid_benchmark
from test.oracles.cluster_ed_oracle import (
    make_sqrt3_6site_spin_cluster,
    make_torus_spin_cluster,
)
from test.oracles.cluster_projection_audit import (
    ClusterProjectionAuditResult,
    ClusterProjectionBranch,
    audit_cluster_projection_competition,
)

OUT_SUBDIR = Path("data/processed/benchmarks/wave3")


def _best_pav_by_order(
    branches_in: tuple[ClusterProjectionBranch, ...],
    orders: set[str],
) -> tuple[float | None, float | None]:
    cands = [
        b
        for b in branches_in
        if b.is_kkt_admissible
        and b.is_physical
        and b.order_label in orders
        and b.e_proj_per_site is not None
    ]
    if not cands:
        return None, None
    best_b = min(cands, key=lambda x: float(x.e_proj_per_site or 0.0))
    return best_b.e_proj_per_site, best_b.physical_weight


def _branch_energy_by_order(
    branches: tuple[BranchSolveRecord, ...],
    orders: set[str],
) -> float | None:
    vals = [b.energy_per_site for b in branches if b.is_kkt_admissible and b.order_label in orders]
    return min(vals) if vals else None


def _win_summary(
    res: MultiCellPointResult, *, physical: bool = True
) -> tuple[float | None, str, float]:
    w = res.physical_unprojected_winner if physical else res.unprojected_winner
    if w is None:
        return None, res.status, 1.0
    return w.energy_per_site, w.order_label, w.max_gauge_residual


def _run_cut_a_circle(repo_root: Path) -> None:
    """Cut A1: Full Kitaev-Heisenberg circle multi-cell scMFT + exact Klein duality + RPA."""
    cell2 = make_honeycomb_2site()
    cell4 = make_honeycomb_4site_rectangular()
    cell8 = make_honeycomb_supercell(2, 2)
    cfg2 = SolverConfig(
        k_grid_shape=(10, 10),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg4 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg8 = SolverConfig(
        k_grid_shape=(5, 5),
        max_iterations=65,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )

    anchor_degs = [116.56505118, 135.0, 296.56505118, 315.0]
    base_degs = [float(d) for d in range(0, 360, 10)]
    all_degs = sorted({round(d, 8) for d in (base_degs + anchor_degs)})

    cols = [
        "phi_deg",
        "phi_over_pi",
        "J_pauli",
        "K_pauli",
        "J_spin12",
        "K_spin12",
        "e_2site",
        "ord_2site",
        "e_4site_raw",
        "ord_4site_raw",
        "e_4site_phys",
        "ord_4site_phys",
        "ghost_w0_flag",
        "e_2x2_phys",
        "ord_2x2_phys",
        "max_g_4site",
        "klein_e_diff_4site",
        "klein_e_diff_2x2",
        "klein_spec_diff_2x2",
        "e_qsl",
        "e_fm",
        "e_neel",
        "e_stripy",
        "e_zigzag",
    ]
    rows: list[str] = []
    max_klein_e = 0.0
    max_klein_spec = 0.0
    ghost_count = 0

    for deg in all_degs:
        phi = math.radians(deg)
        j_val, k_val = math.cos(phi), math.sin(phi)
        params = ModelParameters(K=k_val, J=j_val)

        r2 = solve_multicell_competition(cell2, params, cfg2)
        r4 = solve_multicell_competition(cell4, params, cfg4)
        r8 = solve_multicell_competition(cell8, params, cfg8)

        # For rectangular_4site, Klein duality with O_Z twist is exact on O_Z-block-diagonal states
        # (z-FM, z-Neel, z-Stripy, z-Zigzag, QSL); on 2x2 supercell it is exact for ALL states.
        oz_cands = [
            b
            for b in r4.branches
            if b.is_kkt_admissible
            and not b.is_dimer_zero_weight
            and b.seed_name in ("qsl_fm", "qsl_afm", "fm_z", "neel_z", "stripy_z", "zigzag_z")
        ]
        st4_klein = (
            min(oz_cands, key=lambda b: b.energy_per_site).state
            if oz_cands
            else (
                r4.physical_unprojected_winner.state
                if r4.physical_unprojected_winner is not None
                else r4.branches[0].state
            )
        )
        ver4 = verify_klein_duality_invariance(cell4, k_val, j_val, st4_klein, k_grid_shape=(6, 6))
        st8_win = (
            r8.physical_unprojected_winner.state
            if r8.physical_unprojected_winner is not None
            else r8.branches[0].state
        )
        ver8 = verify_klein_duality_invariance(cell8, k_val, j_val, st8_win, k_grid_shape=(4, 4))
        max_klein_e = max(max_klein_e, ver4.energy_diff, ver8.energy_diff)
        max_klein_spec = max(max_klein_spec, ver8.max_spectral_diff)
        if r4.had_zero_weight_dimer_artifact:
            ghost_count += 1

        e_qsl = _branch_energy_by_order(r4.branches, {"qsl"})
        e_fm = _branch_energy_by_order(r4.branches, {"fm"})
        e_neel = _branch_energy_by_order(r4.branches, {"neel"})
        e_stripy = _branch_energy_by_order(r4.branches, {"stripy"})
        e_zigzag = _branch_energy_by_order(r4.branches, {"zigzag"})
        e2_w, o2_w, _ = _win_summary(r2)
        e4_raw, o4_raw, _ = _win_summary(r4, physical=False)
        e4_ph, o4_ph, g4_ph = _win_summary(r4)
        e8_ph, o8_ph, _ = _win_summary(r8)

        rows.append(
            f"{deg:10.4f} {deg / 180.0:8.5f} {j_val:10.6f} {k_val:10.6f} {4.0 * j_val:10.6f} {4.0 * k_val:10.6f} "
            f"{fmt_opt(e2_w)} {o2_w:18s} "
            f"{fmt_opt(e4_raw)} {o4_raw:18s} "
            f"{fmt_opt(e4_ph)} {o4_ph:18s} "
            f"{int(r4.had_zero_weight_dimer_artifact):1d} "
            f"{fmt_opt(e8_ph)} {o8_ph:18s} "
            f"{g4_ph:10.2e} "
            f"{ver4.energy_diff:10.2e} {ver8.energy_diff:10.2e} {ver8.max_spectral_diff:10.2e} "
            f"{fmt_opt(e_qsl)} {fmt_opt(e_fm)} {fmt_opt(e_neel)} {fmt_opt(e_stripy)} {fmt_opt(e_zigzag)}"
        )

    dat_path = repo_root / OUT_SUBDIR / "hc04_cut_a_kh_circle_multicell.dat"
    write_acid_benchmark(
        dat_path,
        dataset="hc04_cut_a_kh_circle_multicell",
        description="Cut A: Full Kitaev-Heisenberg circle (K=sin phi, J=cos phi) across 2-site, 4-site rectangular, and 8-site 2x2 scMFT with exact Klein duality and zero-weight ghost dimer flags",
        columns=cols,
        rows=rows,
        geometry="primitive_2site (10x10), rectangular_4site (6x6), supercell_8site_2x2 (5x5)",
        parameters={
            "n_angles": len(all_degs),
            "anchor_angles_deg": anchor_degs,
            "max_klein_energy_diff": max_klein_e,
            "max_klein_spectral_diff_2x2": max_klein_spec,
            "ghost_dimer_artifact_angles": ghost_count,
        },
        repo_root=repo_root,
    )
    print(
        f"[Cut A1] Wrote {dat_path} ({len(rows)} rows, max_klein_e={max_klein_e:.2e}, ghost={ghost_count})"
    )


def _run_cut_a_projection(repo_root: Path) -> None:
    """Cut A2: Exact N=8 (2x2) & N=12 (2x3) Gutzwiller PAV/VAP vs exact spin-ED on Cut A."""
    rep_degs = [
        0.0,
        30.0,
        75.0,
        90.0,
        116.56505118,
        150.0,
        180.0,
        225.0,
        255.0,
        270.0,
        296.56505118,
        330.0,
    ]
    clusters = (make_torus_spin_cluster(2, 2), make_torus_spin_cluster(2, 3))
    cols = [
        "N_sites",
        "cluster",
        "phi_deg",
        "J_pauli",
        "K_pauli",
        "e_ed",
        "ed_gap",
        "unproj_winner",
        "unproj_order",
        "e_unproj_best",
        "proj_winner",
        "proj_order",
        "e_pav_best",
        "e_vap",
        "vap_weight",
        "e_pav_qsl",
        "w_qsl",
        "e_pav_fm",
        "e_pav_neel",
        "e_pav_stripy",
        "e_pav_zigzag",
        "unproj_below_ed",
        "zero_weight_rej",
        "proj_reversal",
        "sandwich_valid",
        "max_g_res",
    ]
    rows: list[str] = []
    reversals = 0
    zero_rejs = 0
    all_sand_ok = True

    for cl in clusters:
        twists = ((-1, -1), (-1, 1), (1, -1), (1, 1)) if cl.n_sites == 8 else ((-1, -1), (1, -1))
        for deg in rep_degs:
            phi = math.radians(deg)
            j_val, k_val = math.cos(phi), math.sin(phi)
            params = ModelParameters(K=k_val, J=j_val)
            aud = audit_cluster_projection_competition(
                cl,
                params,
                seed_branches=("qsl_fm", "qsl_afm", "fm_z", "neel_z", "stripy", "zigzag"),
                twists=twists,
                run_vap=True,
                vap_maxiter=25 if cl.n_sites == 8 else 15,
            )
            if aud.projection_reversal:
                reversals += 1
            zero_rejs += aud.zero_weight_rejected_count
            all_sand_ok = all_sand_ok and aud.sandwich_valid

            e_q, w_q = _best_pav_by_order(aud.branches, {"qsl"})
            e_fm, _ = _best_pav_by_order(aud.branches, {"fm"})
            e_nl, _ = _best_pav_by_order(aud.branches, {"neel"})
            e_st, _ = _best_pav_by_order(aud.branches, {"stripy"})
            e_zz, _ = _best_pav_by_order(aud.branches, {"zigzag"})
            unp_below = any(b.is_kkt_admissible and b.unproj_below_ed for b in aud.branches)
            max_g = max(
                (b.max_gauge_residual for b in aud.branches if b.is_kkt_admissible), default=1.0
            )
            rows.append(
                f"{cl.n_sites:3d} {cl.name:14s} {deg:10.4f} {j_val:10.6f} {k_val:10.6f} "
                f"{aud.ed.e_ed_per_site:12.6f} {aud.ed.spectral_gap:10.6f} "
                f"{str(aud.unprojected_winner or 'none'):18s} {str(aud.unprojected_winner_order or 'none'):18s} {fmt_opt(aud.unprojected_best_e)} "
                f"{str(aud.projected_winner or 'none'):18s} {str(aud.projected_winner_order or 'none'):18s} "
                f"{fmt_opt(aud.e_pav_best_per_site)} {fmt_opt(aud.e_vap_per_site)} "
                f"{(f'{aud.vap_weight:10.3e}' if aud.vap_weight is not None else '       nan')} "
                f"{fmt_opt(e_q)} {(f'{w_q:10.3e}' if w_q is not None else '       nan')} "
                f"{fmt_opt(e_fm)} {fmt_opt(e_nl)} {fmt_opt(e_st)} {fmt_opt(e_zz)} "
                f"{int(unp_below):1d} {aud.zero_weight_rejected_count:2d} "
                f"{int(aud.projection_reversal):1d} {int(aud.sandwich_valid):1d} {max_g:10.2e}"
            )

    dat_path = repo_root / OUT_SUBDIR / "hc04_cut_a_kh_projection_ed_n8_n12.dat"
    write_acid_benchmark(
        dat_path,
        dataset="hc04_cut_a_kh_projection_ed_n8_n12",
        description="Cut A: Exact N=8 (2x2) and N=12 (2x3) spin-ED vs positive-weight (w>1e-14) Gutzwiller PAV/VAP across 12 representative Kitaev-Heisenberg phase points",
        columns=cols,
        rows=rows,
        geometry="torus_2x2_N8 and torus_2x3_N12",
        parameters={
            "representative_angles_deg": rep_degs,
            "n_reversals": reversals,
            "total_zero_weight_rejected": zero_rejs,
            "all_sandwiches_valid": all_sand_ok,
        },
        repo_root=repo_root,
    )
    print(
        f"[Cut A2] Wrote {dat_path} ({len(rows)} rows, reversals={reversals}, zero_rej={zero_rejs}, sand={all_sand_ok})"
    )


def _run_cut_b1_k_gamma(repo_root: Path) -> None:
    """Slice B1: Pure K=-1, Gamma in [-0.6, +0.6], Gamma'=0 across 2-, 4-, 6-, and 18-site cells."""
    cell2 = make_honeycomb_2site()
    cell4 = make_honeycomb_4site_rectangular()
    cell6 = make_honeycomb_6site_sqrt3()
    cell18 = make_honeycomb_supercell(3, 3)
    cl6 = make_sqrt3_6site_spin_cluster()
    cl8 = make_torus_spin_cluster(2, 2)

    cfg2 = SolverConfig(
        k_grid_shape=(10, 10),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg4 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg6 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg18 = SolverConfig(
        k_grid_shape=(4, 4),
        max_iterations=65,
        tol_correlator=1e-9,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )

    gammas = [round(-0.60 + 0.05 * i, 4) for i in range(25)]
    anchor_18 = {-0.50, -0.40, 0.0, 0.40, 0.50, 0.60}
    anchor_proj = {-0.60, -0.50, -0.40, 0.0, 0.40, 0.50, 0.60}

    cols = [
        "Gamma_pauli",
        "Gamma_spin12",
        "neg_j_min_eig",
        "pol_gauge_stable",
        "rpa_lam_spin",
        "rpa_spin_class",
        "rpa_lam_full",
        "rpa_full_class",
        "e_2site_qsl",
        "e_2site_best",
        "ord_2site",
        "e_4site_best",
        "ord_4site",
        "e_6site_best",
        "ord_6site",
        "e_6site_ghost_w0",
        "e_18site_3x3",
        "ord_18site",
        "n6_e_ed",
        "n6_e_pav_2s",
        "n6_e_pav_best",
        "n6_e_vap",
        "n6_proj_winner",
        "n6_proj_seed",
        "n6_proj_origin",
        "n8_e_ed",
        "n8_e_pav_best",
        "n8_e_vap",
        "n8_proj_rev",
    ]
    rows: list[str] = []

    for gam in gammas:
        p = ModelParameters(K=-1.0, Gamma=gam, Gamma_prime=0.0)
        pol_rep = analyze_polarized_stability(p)
        st2_q, m2_q = solve_self_consistent_mean_field(
            cell2, p, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg2
        )
        rpa_s = scan_rpa_brillouin_zone(
            p, st2_q, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=False
        )
        rpa_f = scan_rpa_brillouin_zone(
            p, st2_q, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=True
        )

        r2 = solve_multicell_competition(cell2, p, cfg2)
        r4 = solve_multicell_competition(cell4, p, cfg4)
        r6 = solve_multicell_competition(cell6, p, cfg6)
        e2_q = _branch_energy_by_order(r2.branches, {"qsl"})
        e6_gh = _branch_energy_by_order(r6.branches, {"plaquette_ghost_w0"})

        e18, ord18 = (
            _win_summary(solve_multicell_competition(cell18, p, cfg18))[:2]
            if gam in anchor_18
            else (None, "not_run")
        )

        n6_ed = n6_2s = n6_best = n6_vap = n8_ed = n8_best = n8_vap = None
        n6_win = n6_seed = n6_orig = "not_run"
        n8_rev = -1
        if gam in anchor_proj:
            a6 = audit_cluster_projection_competition(cl6, p, run_vap=True, vap_maxiter=30)
            n6_ed = a6.ed.e_ed_per_site
            b2s_6 = [
                b for b in a6.branches if b.seed_name == "bloch_2site_qsl_fm" and b.is_physical
            ]
            n6_2s = b2s_6[0].e_proj_per_site if b2s_6 else None
            n6_best = a6.e_pav_best_per_site
            n6_vap = a6.e_vap_per_site
            n6_win = str(a6.projected_winner_order or "none")
            n6_seed = str(a6.projected_winner or "none")
            n6_orig = str(a6.projected_winner_origin or "none")

            a8 = audit_cluster_projection_competition(cl8, p, run_vap=True, vap_maxiter=25)
            n8_ed = a8.ed.e_ed_per_site
            n8_best = a8.e_pav_best_per_site
            n8_vap = a8.e_vap_per_site
            n8_rev = int(a8.projection_reversal)

        del m2_q
        e2_w, o2_w, _ = _win_summary(r2)
        e4_w, o4_w, _ = _win_summary(r4)
        e6_w, o6_w, _ = _win_summary(r6)
        rows.append(
            f"{gam:10.4f} {4.0 * gam:10.4f} {float(np.min(pol_rep.gauge_hessian_eigenvalues)):11.5f} "
            f"{int(pol_rep.is_gauge_stable):1d} "
            f"{rpa_s.min_fluct_eig_global:11.5f} {rpa_s.instability_class:24s} "
            f"{rpa_f.min_fluct_eig_global:11.5f} {rpa_f.instability_class:24s} "
            f"{fmt_opt(e2_q)} {fmt_opt(e2_w)} {o2_w:16s} "
            f"{fmt_opt(e4_w)} {o4_w:18s} "
            f"{fmt_opt(e6_w)} {o6_w:18s} "
            f"{fmt_opt(e6_gh)} "
            f"{fmt_opt(e18)} {ord18:18s} "
            f"{fmt_opt(n6_ed)} {fmt_opt(n6_2s)} {fmt_opt(n6_best)} {fmt_opt(n6_vap)} "
            f"{n6_win:16s} {n6_seed:20s} {n6_orig:26s} "
            f"{fmt_opt(n8_ed)} {fmt_opt(n8_best)} {fmt_opt(n8_vap)} {n8_rev:2d}"
        )

    dat_path = repo_root / OUT_SUBDIR / "hc04_cut_b1_k_gamma_multicell.dat"
    write_acid_benchmark(
        dat_path,
        dataset="hc04_cut_b1_k_gamma_multicell",
        description="Slice B1: Pure K=-1, Gamma in [-0.60, +0.60], Gamma'=0 across 2-site, 4-site, 6-site sqrt(3), and 18-site 3x3 cells with -J>0 boundary, static RPA, and N=6,8 ED/PAV/VAP",
        columns=cols,
        rows=rows,
        geometry="2-site, 4-site rect, 6-site sqrt(3), 18-site 3x3 + N=6 sqrt(3) & N=8 2x2 clusters",
        parameters={"K_pauli": -1.0, "Gamma_prime_pauli": 0.0, "gamma_grid": gammas},
        repo_root=repo_root,
    )
    print(f"[Cut B1] Wrote {dat_path} ({len(rows)} rows)")


def _run_cut_b2_rucl3_ray(repo_root: Path) -> None:
    """Slice B2: alpha-RuCl3-inspired ray K=-1, Gamma'=-0.10, Gamma in [0.0, +0.65]."""
    cell2 = make_honeycomb_2site()
    cell4 = make_honeycomb_4site_rectangular()
    cell6 = make_honeycomb_6site_sqrt3()
    cell18 = make_honeycomb_supercell(3, 3)
    cl6 = make_sqrt3_6site_spin_cluster()
    cl8 = make_torus_spin_cluster(2, 2)
    cl12 = make_torus_spin_cluster(2, 3)

    cfg2 = SolverConfig(
        k_grid_shape=(10, 10),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg4 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg6 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cfg18 = SolverConfig(
        k_grid_shape=(4, 4),
        max_iterations=65,
        tol_correlator=1e-9,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )

    gammas = [round(0.05 * i, 4) for i in range(14)]  # 0.00 .. 0.65
    anchor_18 = {0.0, 0.30, 0.50, 0.55, 0.65}
    anchor_n12 = {0.0, 0.30, 0.40, 0.50, 0.55, 0.65}

    cols = [
        "Gamma_pauli",
        "Gamma_spin12",
        "rpa_lam_spin",
        "rpa_spin_class",
        "rpa_lam_full",
        "rpa_full_class",
        "e_2site_qsl",
        "e_4site_best",
        "ord_4site",
        "e_4site_zigzag",
        "e_6site_best",
        "ord_6site",
        "e_6site_ghost_w0",
        "e_18site_3x3",
        "n6_e_ed",
        "n6_e_pav_best",
        "n8_e_ed",
        "n8_e_pav_qsl",
        "n8_e_pav_bloch_qsl",
        "n8_e_pav_zz",
        "n8_e_vap",
        "n8_proj_rev",
        "n12_e_ed",
        "n12_e_pav_qsl",
        "n12_e_pav_bloch_qsl",
        "n12_e_pav_zz",
        "n12_e_vap",
        "n12_proj_rev",
    ]
    rows: list[str] = []

    for gam in gammas:
        p = ModelParameters(K=-1.0, Gamma=gam, Gamma_prime=-0.10)
        st2_q, _ = solve_self_consistent_mean_field(
            cell2, p, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg2
        )
        rpa_s = scan_rpa_brillouin_zone(
            p, st2_q, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=False
        )
        rpa_f = scan_rpa_brillouin_zone(
            p, st2_q, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=True
        )

        r2 = solve_multicell_competition(cell2, p, cfg2)
        r4 = solve_multicell_competition(cell4, p, cfg4)
        r6 = solve_multicell_competition(cell6, p, cfg6)
        e2_q = _branch_energy_by_order(r2.branches, {"qsl"})
        e6_gh = _branch_energy_by_order(r6.branches, {"plaquette_ghost_w0"})
        e4_zz = _branch_energy_by_order(r4.branches, {"zigzag"})

        e18 = (
            _win_summary(solve_multicell_competition(cell18, p, cfg18))[0]
            if gam in anchor_18
            else None
        )

        a6 = audit_cluster_projection_competition(cl6, p, run_vap=False)
        a8 = audit_cluster_projection_competition(cl8, p, run_vap=True, vap_maxiter=25)
        # Strictly finite_cluster_kkt branches for n8/n12_e_pav_qsl; bloch_ref_e_pav exported separately.
        qsl8 = [
            b.e_proj_per_site
            for b in a8.branches
            if b.parent_origin == "finite_cluster_kkt"
            and b.is_kkt_admissible
            and b.is_physical
            and b.order_label == "qsl"
            and b.e_proj_per_site is not None
        ]
        zz8 = [
            b.e_proj_per_site
            for b in a8.branches
            if b.parent_origin == "finite_cluster_kkt"
            and b.is_kkt_admissible
            and b.is_physical
            and b.order_label == "zigzag"
            and b.e_proj_per_site is not None
        ]

        n12_ed = n12_q = n12_qb = n12_z = n12_v = None
        n12_rev = -1
        if gam in anchor_n12:
            a12 = audit_cluster_projection_competition(
                cl12,
                p,
                seed_branches=("qsl_fm", "fm_111", "zigzag", "zigzag_ac"),
                twists=((-1, -1), (1, -1)),
                run_vap=True,
                vap_maxiter=15,
            )
            n12_ed = a12.ed.e_ed_per_site
            q12 = [
                b.e_proj_per_site
                for b in a12.branches
                if b.parent_origin == "finite_cluster_kkt"
                and b.is_kkt_admissible
                and b.is_physical
                and b.order_label == "qsl"
                and b.e_proj_per_site is not None
            ]
            z12 = [
                b.e_proj_per_site
                for b in a12.branches
                if b.parent_origin == "finite_cluster_kkt"
                and b.is_kkt_admissible
                and b.is_physical
                and b.order_label == "zigzag"
                and b.e_proj_per_site is not None
            ]
            n12_q = min(q12) if q12 else None
            n12_qb = a12.bloch_ref_e_pav
            n12_z = min(z12) if z12 else None
            n12_v = a12.e_vap_per_site
            n12_rev = int(a12.projection_reversal)

        e4_w, o4_w, _ = _win_summary(r4)
        e6_w, o6_w, _ = _win_summary(r6)
        rows.append(
            f"{gam:10.4f} {4.0 * gam:10.4f} "
            f"{rpa_s.min_fluct_eig_global:11.5f} {rpa_s.instability_class:24s} "
            f"{rpa_f.min_fluct_eig_global:11.5f} {rpa_f.instability_class:24s} "
            f"{fmt_opt(e2_q)} {fmt_opt(e4_w)} {o4_w:18s} "
            f"{fmt_opt(e4_zz)} {fmt_opt(e6_w)} {o6_w:18s} "
            f"{fmt_opt(e6_gh)} {fmt_opt(e18)} {a6.ed.e_ed_per_site:12.6f} {fmt_opt(a6.e_pav_best_per_site)} "
            f"{a8.ed.e_ed_per_site:12.6f} {fmt_opt(min(qsl8) if qsl8 else None)} {fmt_opt(a8.bloch_ref_e_pav)} {fmt_opt(min(zz8) if zz8 else None)} "
            f"{fmt_opt(a8.e_vap_per_site)} {int(a8.projection_reversal):1d} "
            f"{fmt_opt(n12_ed)} {fmt_opt(n12_q)} {fmt_opt(n12_qb)} {fmt_opt(n12_z)} {fmt_opt(n12_v)} {n12_rev:2d}"
        )

    dat_path = repo_root / OUT_SUBDIR / "hc04_cut_b2_rucl3_ray_multicell.dat"
    write_acid_benchmark(
        dat_path,
        dataset="hc04_cut_b2_rucl3_ray_multicell",
        description="Slice B2: alpha-RuCl3-inspired ray K=-1, Gamma'=-0.10, Gamma in [0.00, 0.65] across 2/4/6/18-site cells, static RPA, and exact N=6,8,12 ED/PAV/VAP projection",
        columns=cols,
        rows=rows,
        geometry="2-site, 4-site rect, 6-site sqrt(3), 18-site 3x3 + N=6,8,12 clusters",
        parameters={"K_pauli": -1.0, "Gamma_prime_pauli": -0.10, "gamma_grid": gammas},
        repo_root=repo_root,
    )
    print(f"[Cut B2] Wrote {dat_path} ({len(rows)} rows)")


def _run_cut_b3_field_angles(repo_root: Path) -> None:
    """Slice B3: Field-angle sweeps [111], [110], [001] for pure Kitaev and alpha-RuCl3 ray."""
    cell2 = make_honeycomb_2site()
    cfg2 = SolverConfig(
        k_grid_shape=(10, 10),
        max_iterations=120,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    cl8 = make_torus_spin_cluster(2, 2)
    cl12 = make_torus_spin_cluster(2, 3)

    models = (
        ("pure_kitaev", -1.0, 0.0, 0.0),
        ("rucl3_ray", -1.0, 0.30, -0.10),
    )
    angles = (
        ("111", (1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))),
        ("110", (1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 0.0)),
        ("001", (0.0, 0.0, 1.0)),
    )
    fields = [0.0, 0.05, 0.10, 0.20, 0.30, 0.38, 0.50, 0.60]
    n12_fields = {0.0, 0.10, 0.30, 0.38, 0.50}

    cols = [
        "model",
        "angle",
        "h_pauli",
        "h_spin12",
        "pol_gauge_stable",
        "e_2site_qsl",
        "e_2site_pol",
        "unproj_2s_winner",
        "rpa_lam_min",
        "n8_e_ed",
        "n8_unproj_win",
        "n8_proj_win",
        "n8_e_pav_best",
        "n8_e_vap",
        "n8_vap_w",
        "n8_proj_rev",
        "n8_sand_ok",
        "n8_max_g",
        "n12_e_ed",
        "n12_e_pav_best",
        "n12_e_vap",
        "n12_proj_rev",
        "n12_sand_ok",
    ]
    rows: list[str] = []
    n8_revs = 0
    n12_revs = 0

    h0_cache_8: dict[str, ClusterProjectionAuditResult] = {}
    h0_cache_12: dict[str, ClusterProjectionAuditResult] = {}

    for m_name, k_v, g_v, gp_v in models:
        for a_name, u_vec in angles:
            for h_mag in fields:
                h_t = (h_mag * u_vec[0], h_mag * u_vec[1], h_mag * u_vec[2])
                p = ModelParameters(K=k_v, Gamma=g_v, Gamma_prime=gp_v, h=h_t)
                pol_rep = analyze_polarized_stability(p)

                st_q, met_q = solve_self_consistent_mean_field(
                    cell2, p, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg2
                )
                r2 = solve_multicell_competition(cell2, p, cfg2)
                e_qsl_2 = _branch_energy_by_order(r2.branches, {"qsl"})
                e_pol_2 = pol_rep.energy_per_site_pauli
                rpa_l: float | None = None
                if met_q.converged and met_q.final_gauge_residual <= 1e-8:
                    rpa_l = scan_rpa_brillouin_zone(
                        p, st_q, k_grid_shape=(10, 10), q_grid_shape=(6, 6), include_fock=False
                    ).min_fluct_eig_global

                if h_mag == 0.0 and m_name in h0_cache_8:
                    a8 = h0_cache_8[m_name]
                else:
                    a8 = audit_cluster_projection_competition(
                        cl8,
                        p,
                        seed_branches=("qsl_fm", "fm_kkt")
                        if m_name == "pure_kitaev"
                        else ("qsl_fm", "fm_kkt", "zigzag_ac"),
                        run_vap=True,
                        vap_maxiter=20,
                    )
                    if h_mag == 0.0:
                        h0_cache_8[m_name] = a8
                if a8.projection_reversal:
                    n8_revs += 1
                max_g8 = max(
                    (b.max_gauge_residual for b in a8.branches if b.is_kkt_admissible), default=1.0
                )

                n12_ed = n12_pav = n12_vap = None
                n12_rev = n12_ok = -1
                if h_mag in n12_fields:
                    if h_mag == 0.0 and m_name in h0_cache_12:
                        a12 = h0_cache_12[m_name]
                    else:
                        a12 = audit_cluster_projection_competition(
                            cl12,
                            p,
                            seed_branches=("qsl_fm", "fm_kkt"),
                            twists=((-1, -1), (1, -1)),
                            run_vap=True,
                            vap_maxiter=15,
                        )
                        if h_mag == 0.0:
                            h0_cache_12[m_name] = a12
                    n12_ed = a12.ed.e_ed_per_site
                    n12_pav = a12.e_pav_best_per_site
                    n12_vap = a12.e_vap_per_site
                    n12_rev = int(a12.projection_reversal)
                    n12_ok = int(a12.sandwich_valid)
                    if a12.projection_reversal:
                        n12_revs += 1

                o2_w = _win_summary(r2)[1]
                rows.append(
                    f"{m_name:12s} {a_name:4s} {h_mag:8.4f} {2.0 * h_mag:8.4f} {int(pol_rep.is_gauge_stable):1d} "
                    f"{fmt_opt(e_qsl_2)} {e_pol_2:12.6f} {o2_w:18s} "
                    f"{fmt_opt(rpa_l)} "
                    f"{a8.ed.e_ed_per_site:12.6f} {str(a8.unprojected_winner_order or 'none'):10s} "
                    f"{str(a8.projected_winner_order or 'none'):10s} "
                    f"{fmt_opt(a8.e_pav_best_per_site)} {fmt_opt(a8.e_vap_per_site)} "
                    f"{(f'{a8.vap_weight:10.3e}' if a8.vap_weight is not None else '       nan')} "
                    f"{int(a8.projection_reversal):1d} {int(a8.sandwich_valid):1d} {max_g8:10.2e} "
                    f"{fmt_opt(n12_ed)} {fmt_opt(n12_pav)} {fmt_opt(n12_vap)} {n12_rev:2d} {n12_ok:2d}"
                )

    dat_path = repo_root / OUT_SUBDIR / "hc04_cut_b3_field_angles_projection.dat"
    write_acid_benchmark(
        dat_path,
        dataset="hc04_cut_b3_field_angles_projection",
        description="Slice B3: Field-angle sweeps [111], [110], [001] at (K=-1,Gamma=0) and (K=-1,Gamma=0.3,Gamma'=-0.10) auditing KKT gauge stability, static RPA, and N=8,12 ED/PAV/VAP ordering",
        columns=cols,
        rows=rows,
        geometry="primitive_2site (10x10) + torus_2x2_N8 + torus_2x3_N12",
        parameters={
            "models": [m[0] for m in models],
            "angles": [a[0] for a in angles],
            "fields_pauli": fields,
            "n8_projection_reversals": n8_revs,
            "n12_projection_reversals": n12_revs,
        },
        repo_root=repo_root,
    )
    print(f"[Cut B3] Wrote {dat_path} ({len(rows)} rows, n8_rev={n8_revs}, n12_rev={n12_revs})")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Generate HC-04 multi-cell phase-diagram benchmarks."
    )
    parser.add_argument(
        "--cut",
        choices=("all", "a1", "a2", "b1", "b2", "b3"),
        default="all",
        help="Benchmark cut to execute.",
    )
    args = parser.parse_args()
    repo_root = Path(__file__).resolve().parents[2]

    if args.cut in ("all", "a1"):
        _run_cut_a_circle(repo_root)
    if args.cut in ("all", "a2"):
        _run_cut_a_projection(repo_root)
    if args.cut in ("all", "b1"):
        _run_cut_b1_k_gamma(repo_root)
    if args.cut in ("all", "b2"):
        _run_cut_b2_rucl3_ray(repo_root)
    if args.cut in ("all", "b3"):
        _run_cut_b3_field_angles(repo_root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
