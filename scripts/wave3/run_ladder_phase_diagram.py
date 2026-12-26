#!/usr/bin/env python3
"""Issue #55 Wave-3 runner: 2-leg Kitaev-Gamma-[111]-field ladder scMFT sweeps (arXiv:2007.07259).

Runs controlled multi-sector (``W_p = +1`` flux-free, ``W_p = -1`` pi-flux, and symmetry-breaking
inhomogeneous scMFT) ``(phi, h_[111])`` phase-diagram sweeps on the Sorensen armchair-wrapped
``regular_2leg_ladder`` under ``conventions-v3.0``, with optional ACID ``.dat`` + ``.meta.json``
export (reusing ``scripts/wave3/_common_hc04.py``).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Literal

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))
if str(REPO_ROOT / "scripts" / "wave3") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts" / "wave3"))

from _common_hc04 import fmt_opt, write_acid_benchmark  # noqa: E402

from kitaev_mf.services.ladder_phase_diagram import (  # noqa: E402
    DEFAULT_AFM_PHI_OVER_PI,
    DEFAULT_FM_PHI_OVER_PI,
    DEFAULT_H_SPIN12_GRID,
    ConvergenceConfig,
    LadderSweepResult,
    sweep_ladder_phase_diagram,
)
from kitaev_mf.services.real_space_cylinder import BoundaryCondition  # noqa: E402

SWEEP_COLUMNS: list[str] = [
    "phi_over_pi",
    "h_spin12",
    "K_pauli",
    "Gamma_pauli",
    "h_pauli",
    "e_flux_free",
    "e_pi_flux",
    "e_inhom",
    "e_winner",
    "delta_e_pi_minus_0",
    "winner_sector",
    "phase_tag",
    "wp_pf_winner",
    "wp_pf_std",
    "wp_link_winner",
    "wp_pf_ff",
    "wp_pf_pi",
    "m_par_winner",
    "m_perp_winner",
    "m_site_std",
    "max_abs_leg_u",
    "min_abs_rung_u",
    "bdg_gap_aux",
    "max_gauge_res",
    "dc_err",
    "chi_h",
    "chi_phi",
    "conv_ff",
    "conv_pi",
    "conv_inhom",
    "ret_ff",
    "ret_pi",
    "ghost_dimer_flag",
]


def format_sweep_rows(sweep: LadderSweepResult) -> list[str]:
    """Serialize a ``LadderSweepResult`` into fixed-width ASCII data rows."""
    rows: list[str] = []
    for i_p, _phi in enumerate(sweep.phi_over_pi_grid):
        for i_h, _h in enumerate(sweep.h_spin12_grid):
            pt = sweep.point_at(i_p, i_h)
            c = pt.couplings
            w = pt.winner
            chi_h = sweep.chi_h_grid.get((i_p, i_h))
            chi_phi = sweep.chi_phi_grid.get((i_p, i_h))
            row = " ".join(
                [
                    f"{c.phi_over_pi:9.4f}",
                    f"{c.h_spin12:8.4f}",
                    f"{c.K_pauli:10.6f}",
                    f"{c.Gamma_pauli:10.6f}",
                    f"{c.h_pauli:9.6f}",
                    f"{pt.flux_free.energy_per_site:12.6f}",
                    f"{pt.pi_flux.energy_per_site:12.6f}",
                    f"{pt.inhomogeneous.energy_per_site:12.6f}",
                    f"{pt.winner_energy_per_site:12.6f}",
                    f"{pt.delta_e_pi_minus_zero:12.6f}",
                    f"{pt.winner_sector:>13s}",
                    f"{pt.phase_tag:>23s}",
                    f"{w.wp_pfaffian_mean:10.6f}",
                    f"{w.wp_pfaffian_std:9.6f}",
                    f"{w.wp_link_mean:10.6f}",
                    f"{pt.flux_free.wp_pfaffian_mean:10.6f}",
                    f"{pt.pi_flux.wp_pfaffian_mean:10.6f}",
                    f"{w.m_parallel_mean:10.6f}",
                    f"{w.m_perp_mean:10.6f}",
                    f"{w.m_site_std:9.6f}",
                    f"{w.max_abs_leg_u:9.6f}",
                    f"{w.min_abs_rung_u:9.6f}",
                    f"{w.bdg_gap_aux:10.6f}",
                    f"{w.max_gauge_residual:11.3e}",
                    f"{w.double_counting_residual:11.3e}",
                    fmt_opt(chi_h, width=12, prec=5),
                    fmt_opt(chi_phi, width=12, prec=5),
                    f"{int(pt.flux_free.converged):1d}",
                    f"{int(pt.pi_flux.converged):1d}",
                    f"{int(pt.inhomogeneous.converged):1d}",
                    f"{int(pt.flux_free.sector_retained):1d}",
                    f"{int(pt.pi_flux.sector_retained):1d}",
                    f"{int(pt.unprojected_dimer_ghost_flag):1d}",
                ]
            )
            rows.append(row)
    return rows


def export_sweep_acid(
    sweep: LadderSweepResult,
    out_dir: Path,
    *,
    repo_root: Path = REPO_ROOT,
) -> tuple[Path, Path]:
    """Write an ACID ``.dat`` table and SHA-256 ``.meta.json`` sidecar for ``sweep``."""
    stem = f"issue55_ladder_2007_07259_{sweep.window_name}_lx{sweep.Lx}_{sweep.bc_x}"
    dat_path = out_dir / f"{stem}.dat"
    meta_path = write_acid_benchmark(
        dat_path,
        dataset=stem,
        description=(
            f"Issue #55 arXiv:2007.07259 regular_2leg_ladder ({sweep.window_name.upper()} window, "
            f"Lx={sweep.Lx}, N={2 * sweep.Lx}, bc_x={sweep.bc_x}, T={sweep.temperature:.1e}, "
            f"n_eq30_hexagons={sweep.n_eq30_hexagons}, n_squares={sweep.n_four_site_squares}) "
            f"multi-sector 4-Majorana scMFT sweep for kitaev-vison-dynamics#2 "
            f"(filter delta_e_pi_minus_0 on conv_ff==1 & conv_pi==1 & ret_ff==1 & ret_pi==1; "
            f"use phase_tag for physical symmetry class; bdg_gap_aux is auxiliary_bdg_quasiparticle_only)"
        ),
        columns=SWEEP_COLUMNS,
        rows=format_sweep_rows(sweep),
        geometry=(
            f"regular_2leg_ladder Lx={sweep.Lx} (N={2 * sweep.Lx}, bc_x={sweep.bc_x}, "
            f"n_eq30_hexagons={sweep.n_eq30_hexagons}, n_squares={sweep.n_four_site_squares})"
        ),
        parameters={
            "handoff_target": "lufreitas0000/kitaev-vison-dynamics#2",
            "downstream_hypotheses": ["HC-KVD-01", "HC-KVD-02"],
            "window": sweep.window_name,
            "Lx": sweep.Lx,
            "N_sites": 2 * sweep.Lx,
            "bc_x": sweep.bc_x,
            "temperature": sweep.temperature,
            "n_eq30_hexagons": sweep.n_eq30_hexagons,
            "n_four_site_squares": sweep.n_four_site_squares,
            "phi_over_pi_grid": list(sweep.phi_over_pi_grid),
            "h_spin12_grid": list(sweep.h_spin12_grid),
            "convergence_summary": sweep.convergence_summary(),
            "consumer_guidance": {
                "delta_e_pi_minus_0": (
                    "Raw channel energy difference (e_pi_flux - e_flux_free) even when uniform "
                    "flux sectors melt; downstream consumers MUST filter on "
                    "conv_ff==1 & conv_pi==1 & ret_ff==1 & ret_pi==1 for physical vison-sector splittings."
                ),
                "phase_classification": (
                    "Use phase_tag for physical symmetry/phase classification; winner_sector reports "
                    "'inhomogeneous' whenever both uniform flux sectors melt (wp_pf_mean <= 0.2, "
                    "e.g., polarized_111 or intermediate_crossover)."
                ),
                "bdg_gap_aux": "auxiliary_bdg_quasiparticle_only (X-02); not a physical spin or vison gap.",
                "ghost_and_dimer_caveats": (
                    "ghost_dimer_flag==1 flags unprojected eta=-1 zero-weight (w=0) decoupled dimer "
                    "artifacts (e.g., AFM phi=-0.15*pi low-h where unprojected E_MF < E_ED); at FM "
                    "phi=+0.85*pi, unprojected scMFT decouples into physical (w_2>=0.50) z-rung dimers "
                    "keeping Wp_pf>+0.87 with Wp_link=0, whereas entangled spin-ED gives <W_p>_ED<0 in "
                    "Sorensen's A_Gamma phase."
                ),
            },
        },
        repo_root=repo_root,
    )
    return (dat_path, meta_path)


def _parse_float_list(raw: str) -> tuple[float, ...]:
    return tuple(float(tok.strip()) for tok in raw.split(",") if tok.strip())


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for Issue #55 ladder phase-diagram sweeps."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--window",
        choices=("afm", "fm", "both"),
        default="both",
        help="Sorensen coupling window to sweep (default: both).",
    )
    parser.add_argument("--lx", type=int, default=8, help="Number of rungs Lx (even for PBC/APBC).")
    parser.add_argument(
        "--bc-x",
        choices=("pbc", "apbc", "obc"),
        default="pbc",
        help="Longitudinal boundary condition (default: pbc).",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=0.0,
        help="Thermal smearing temperature (use 0.0 for PBC/APBC, e.g. 1e-3 for OBC h>0).",
    )
    parser.add_argument("--tol", type=float, default=1e-9, help="Fixed-point residual tolerance.")
    parser.add_argument(
        "--h-grid",
        type=str,
        default="",
        help="Optional comma-separated h_spin12 grid overriding DEFAULT_H_SPIN12_GRID.",
    )
    parser.add_argument(
        "--phi-grid",
        type=str,
        default="",
        help="Optional comma-separated phi/pi grid (only for afm/fm; use --phi-grid=-0.15,... for negatives).",
    )
    parser.add_argument(
        "--export-dir",
        type=Path,
        default=None,
        help="Optional directory to write ACID .dat + .meta.json files.",
    )
    parser.add_argument(
        "--json-summary",
        action="store_true",
        help="Print machine-readable JSON convergence and phase summaries.",
    )
    args = parser.parse_args(argv)
    if args.phi_grid and args.window == "both":
        parser.error("--phi-grid requires --window afm or --window fm")

    bc_x: BoundaryCondition = args.bc_x
    h_grid = _parse_float_list(args.h_grid) if args.h_grid else DEFAULT_H_SPIN12_GRID
    cfg = ConvergenceConfig(tol=args.tol, temperature=args.temperature)

    windows: list[tuple[Literal["afm", "fm"], tuple[float, ...]]] = []
    if args.window in ("afm", "both"):
        phi_afm = (
            _parse_float_list(args.phi_grid)
            if (args.phi_grid and args.window == "afm")
            else DEFAULT_AFM_PHI_OVER_PI
        )
        windows.append(("afm", phi_afm))
    if args.window in ("fm", "both"):
        phi_fm = (
            _parse_float_list(args.phi_grid)
            if (args.phi_grid and args.window == "fm")
            else DEFAULT_FM_PHI_OVER_PI
        )
        windows.append(("fm", phi_fm))

    summaries: list[dict[str, object]] = []
    for win_name, phi_grid in windows:
        sweep = sweep_ladder_phase_diagram(
            window_name=win_name,
            phi_over_pi_grid=phi_grid,
            h_spin12_grid=h_grid,
            Lx=args.lx,
            bc_x=bc_x,
            config=cfg,
        )
        summary = sweep.convergence_summary()
        if args.export_dir is not None:
            dat_p, meta_p = export_sweep_acid(sweep, args.export_dir)
            summary["dat_path"] = str(dat_p)
            summary["meta_path"] = str(meta_p)
        summaries.append(summary)

    if args.json_summary:
        print(json.dumps(summaries, indent=2))
    else:
        for s in summaries:
            print(
                f"[{s['window']}] Lx={s['Lx']} bc_x={s['bc_x']} T={s['temperature']:.1e} "
                f"conv={s['sector_converged']} / {s['total_points']} "
                f"winners={s['winner_counts']} phases={s['phase_counts']} "
                f"ghost_dimers={s['unprojected_dimer_ghost_points']} "
                f"max_dc_err={s['max_double_counting_err']:.2e}"
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
