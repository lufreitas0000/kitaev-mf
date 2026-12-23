"""Locked M3.4 Wave 4 paired nonlinear-solver campaign runner for kitaev-mf."""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime
import hashlib
import json
import math
import os
import platform
import statistics
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import torch
import yaml

from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.domain.wave4_contract import ExperimentContract
from kitaev_mf.domain.wave4_trials import PairedCase
from kitaev_mf.infra.linalg_backend import TorchBackend
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.seeds import (
    add_controlled_perturbation,
    make_polarized_seed,
    make_qsl_seed,
)
from kitaev_mf.services.solver import solve_self_consistent_mean_field

PROTOCOL_ID = "M3.4-WAVE4-LOCKED-2026-12-07"
H_GRID_PRIMARY: tuple[float, ...] = tuple(round(0.05 * idx, 4) for idx in range(21))
HELDOUT_QSL_FIELDS: tuple[float, ...] = (0.025, 0.075, 0.125)
HELDOUT_POL_FIELDS: tuple[float, ...] = (0.425, 0.725)
SOLVER_METHODS: tuple[str, ...] = ("fp", "picard", "diis", "broyden", "jfnk")
K_GRID_SHAPE: tuple[int, int] = (16, 16)
PERTURBATION_DELTA: float = 0.15
TOL_CORRELATOR: float = 1e-10
TOL_GAUGE: float = 1e-10
MAX_ITERATIONS: int = 200
MAX_MAP_EVALUATIONS: int = 200


def segment_for_field(h: float) -> str:
    """Partition componentwise [111] field h in [0, 1] with spinodal exclusion."""
    if h <= 0.15 + 1e-12:
        return "qsl_ground_state"
    if h < 0.28:
        return "transition_spinodal_excluded"
    return "polarized_ground_state"


def target_branch_for_segment(segment_id: str, h: float) -> str:
    """Return expected dominant equilibrium branch for oracle classification."""
    if segment_id == "qsl_ground_state":
        return "qsl_branch"
    if segment_id == "polarized_ground_state":
        return "polarized_branch"
    return "qsl_branch" if h < 0.22 else "polarized_branch"


def solver_config_dict(
    method: str, *, max_map_evaluations: int = MAX_MAP_EVALUATIONS
) -> dict[str, Any]:
    """Return canonical frozen hyperparameters matching SolverConfig defaults."""
    base: dict[str, Any] = {
        "method": method,
        "k_grid_shape": list(K_GRID_SHAPE),
        "max_iterations": MAX_ITERATIONS,
        "max_map_evaluations": max_map_evaluations,
        "tol_correlator": TOL_CORRELATOR,
        "tol_gauge": TOL_GAUGE,
        "lambda_step": 0.2,
        "skew_mode": "retract_step",
        "precondition_dual": False,
    }
    if method == "picard":
        base["mixing_alpha"] = 0.5
    elif method == "diis":
        base["mixing_alpha"] = 0.5
        base["diis_history_depth"] = 6
        base["diis_reg"] = 1e-12
    elif method == "broyden":
        base["broyden_alpha"] = 0.5
    elif method == "jfnk":
        base["jfnk_gmres_tol"] = 1e-4
        base["jfnk_gmres_maxiter"] = 15
        base["jfnk_eps"] = 1e-7
    return base


def _git_head_sha(repo_root: Path) -> str:
    try:
        sha = subprocess.check_output(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"], text=True
        ).strip()
        if len(sha) == 40:
            return sha.lower()
    except Exception:
        pass
    return "0" * 40


def _git_is_dirty(repo_root: Path) -> bool:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_root), "status", "--porcelain"], text=True
        ).strip()
        return bool(out)
    except Exception:
        return True


def _build_experiment_contract(
    h: float,
    source_sha: str,
    git_dirty: bool,
    max_map_evaluations: int,
) -> ExperimentContract:
    return ExperimentContract.from_mapping(
        {
            "model": {
                "name": "kitaev-honeycomb-2site",
                "couplings": {"K": -1.0},
                "field_xyz": [float(h), float(h), float(h)],
            },
            "geometry": {
                "cell": {
                    "sublattice_count": 2,
                    "bond_types": ["x", "y", "z"],
                    "lattice": "honeycomb_2site",
                },
                "boundary_conditions": "periodic Monkhorst-Pack",
                "k_grid_shape": list(K_GRID_SHAPE),
            },
            "numerics": {
                "precision": "float64",
                "stopping_rule": "max(||Delta U||_inf, ||Delta V||_inf) < tol_correlator and ||g||_inf < tol_gauge",
                "residual_tolerances": {
                    "correlator": TOL_CORRELATOR,
                    "onsite": TOL_CORRELATOR,
                    "gauge": TOL_GAUGE,
                },
                "max_map_evaluations": int(max_map_evaluations),
            },
            "sampling": {
                "population_id": "algebraic_unverified",
                "generator": "scripts/m1_6/run_wave4_paired_campaign.py",
                "version": "1.0",
                "parameters": {"delta": PERTURBATION_DELTA},
                "measure_definition": "componentwise_[111]_gaussian_delta_0.15",
            },
            "provenance": {
                "git_sha": source_sha,
                "git_dirty": bool(git_dirty),
                "python_version": platform.python_version(),
                "numpy_version": np.__version__,
                "torch_version": torch.__version__,
                "platform": platform.platform(),
                "hardware": "cpu-single-thread-worker",
                "blas_backend": "torch-cpu",
                "threads": 1,
            },
        }
    )


def _state_observables(
    state: MeanFieldState, params: ModelParameters
) -> tuple[float, float, float]:
    cell = make_honeycomb_2site()
    energy = float(compute_gaussian_energy(state, cell, params).per_site)
    mag_vec = state.V[:, 0, 1:4].mean(axis=0)
    mag_norm = float(np.linalg.norm(mag_vec))
    u00_abs = float(np.mean(np.abs(state.U[:, 0, 0])))
    return energy, mag_norm, u00_abs


def _classify_branch(
    *,
    converged: bool,
    energy: float,
    mag_norm: float,
    u00_abs: float,
    e_qsl: float,
    e_pol: float,
) -> str:
    if not converged:
        return "nonconverged"
    if abs(energy - e_qsl) < 1e-6 and u00_abs > 0.1:
        return "qsl_branch"
    if abs(energy - e_pol) < 1e-6 and abs(mag_norm - 1.0) < 1e-3:
        return "polarized_branch"
    return "other_stationary"


def _classify_failure(residuals: list[float]) -> str:
    if not residuals or any(not math.isfinite(r) for r in residuals) or residuals[-1] > 1e2:
        return "divergence"
    if len(residuals) >= 10:
        tail = residuals[-10:]
        if max(tail) - min(tail) < 1e-12:
            return "stagnation"
        diffs = np.diff(tail)
        sign_flips = sum(
            1 for idx in range(len(diffs) - 1) if float(diffs[idx]) * float(diffs[idx + 1]) < 0.0
        )
        if sign_flips >= 4 and tail[-1] > 0.5 * min(tail):
            return "oscillation"
    return "iteration_cap"


def _compute_reference_endpoints(h: float, backend: TorchBackend) -> dict[str, Any]:
    """Compute independent unperturbed DIIS QSL & polarized reference branches at field h."""
    cell = make_honeycomb_2site()
    params = ModelParameters(K=-1.0, h=(float(h), float(h), float(h)))
    ref_cfg = SolverConfig(
        k_grid_shape=K_GRID_SHAPE,
        max_iterations=300,
        tol_correlator=1e-11,
        tol_gauge=1e-11,
        method="diis",
        mixing_alpha=0.5,
    )
    qsl_st, _ = solve_self_consistent_mean_field(
        cell, params, make_qsl_seed(cell), ref_cfg, backend
    )
    pol_st, _ = solve_self_consistent_mean_field(
        cell, params, make_polarized_seed(cell, "111"), ref_cfg, backend
    )
    e_qsl, m_qsl, u_qsl = _state_observables(qsl_st, params)
    e_pol, m_pol, u_pol = _state_observables(pol_st, params)
    base_state = qsl_st if h <= 0.22 else pol_st
    return {
        "h": float(h),
        "e_qsl": e_qsl,
        "m_qsl": m_qsl,
        "u00_qsl": u_qsl,
        "e_pol": e_pol,
        "m_pol": m_pol,
        "u00_pol": u_pol,
        "base_state": base_state,
    }


def _run_single_field_seed_task(task: tuple[Any, ...]) -> list[dict[str, Any]]:
    """Run all 5 paired solvers cleanly inside a single-thread worker process."""
    (
        h,
        seed,
        e_qsl,
        e_pol,
        base_U,
        base_V,
        base_lam,
        source_sha,
        git_dirty,
        methods,
        max_map_evals,
    ) = task
    torch.set_num_threads(1)
    cell = make_honeycomb_2site()
    backend = TorchBackend(device="cpu")
    params = ModelParameters(K=-1.0, h=(float(h), float(h), float(h)))
    seg_id = segment_for_field(h)
    base_state = MeanFieldState(U=base_U, V=base_V, lambdas=base_lam)

    # Deterministic per-(h, seed) random perturbation
    h_idx = round(float(h) * 1000)
    rng = np.random.default_rng(np.random.SeedSequence([20261207, h_idx, int(seed)]))
    perturbed = add_controlled_perturbation(base_state, PERTURBATION_DELTA, rng, skew_only=True)
    contract = _build_experiment_contract(h, source_sha, git_dirty, max_map_evals)
    paired_case = PairedCase.from_state(
        protocol_id=PROTOCOL_ID,
        case_id=f"h{h_idx:04d}-s{int(seed):03d}",
        stratum_id=seg_id,
        cohort="confirmatory",
        measure_ref="componentwise_[111]_gaussian_delta_0.15",
        experiment=contract,
        state=perturbed,
        sample_seed=int(seed),
    )
    initial_id = paired_case.initial_state_hash[:16]

    records: list[dict[str, Any]] = []
    for method in methods:
        cfg_kwargs = solver_config_dict(method, max_map_evaluations=max_map_evals)
        cfg = SolverConfig(
            k_grid_shape=tuple(cfg_kwargs["k_grid_shape"]),
            max_iterations=cfg_kwargs["max_iterations"],
            max_map_evaluations=cfg_kwargs["max_map_evaluations"],
            tol_correlator=cfg_kwargs["tol_correlator"],
            tol_gauge=cfg_kwargs["tol_gauge"],
            method=method,
        )
        init_state = paired_case.materialize_state()
        try:
            final_state, metrics = solve_self_consistent_mean_field(
                cell, params, init_state, cfg, backend
            )
            e_fin, m_fin, u_fin = _state_observables(final_state, params)
            raw_res = [float(r) for r in metrics.residual_history]
            if not raw_res or any(not math.isfinite(r) for r in raw_res):
                converged = False
                failure_reason: str | None = "numerical_error"
                raw_res = [r if (math.isfinite(r) and r >= 0.0) else 1.0 for r in raw_res] or [1.0]
            else:
                converged = bool(metrics.converged)
                failure_reason = None if converged else _classify_failure(raw_res)
            n_evals = max(1, int(metrics.map_evaluations), len(raw_res))
        except Exception:
            converged = False
            failure_reason = "numerical_error"
            raw_res = [1.0]
            n_evals = 1
            e_fin, m_fin, u_fin = _state_observables(init_state, params)

        branch_id = _classify_branch(
            converged=converged,
            energy=e_fin,
            mag_norm=m_fin,
            u00_abs=u_fin,
            e_qsl=e_qsl,
            e_pol=e_pol,
        )
        records.append(
            {
                "h": float(h),
                "seed": int(seed),
                "solver": method,
                "initial_state_id": initial_id,
                "branch_id": branch_id,
                "segment_id": seg_id,
                "converged": converged,
                "failure_reason": failure_reason,
                "map_evaluations": n_evals,
                "residual_history": raw_res,
                "history_origin": "raw",
                "energy_per_site": e_fin,
                "magnetization_norm": m_fin,
                "u00_abs": u_fin,
            }
        )
    return records


def wilson_ci_95(k: int, n: int) -> tuple[float, float, float]:
    """Wilson score binomial 95% confidence interval."""
    if n <= 0:
        return 0.0, 0.0, 0.0
    z = 1.959963984540054
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n))
    return p, max(0.0, center - half), min(1.0, center + half)


def compute_heldout_interpolation_errors(
    runs: list[dict[str, Any]],
    refs_by_h: dict[float, dict[str, Any]],
    heldout_fields: tuple[float, ...],
) -> list[dict[str, Any]]:
    """Evaluate strictly within-segment linear interpolation on converged target-branch nodes."""
    # Aggregate target-branch median energy and magnetization on primary grid points per segment
    nodes_by_seg: dict[str, list[tuple[float, float, float]]] = {}
    grid_hs = sorted(
        {r["h"] for r in runs if segment_for_field(r["h"]) != "transition_spinodal_excluded"}
    )
    for h_val in grid_hs:
        seg = segment_for_field(h_val)
        tgt_branch = target_branch_for_segment(seg, h_val)
        matching = [
            r
            for r in runs
            if abs(r["h"] - h_val) < 1e-12 and r["converged"] and r["branch_id"] == tgt_branch
        ]
        if not matching:
            continue
        e_med = statistics.median(r["energy_per_site"] for r in matching)
        m_med = statistics.median(r["magnetization_norm"] for r in matching)
        nodes_by_seg.setdefault(seg, []).append((h_val, e_med, m_med))

    reports: list[dict[str, Any]] = []
    for h_test in heldout_fields:
        seg = segment_for_field(h_test)
        nodes = sorted(nodes_by_seg.get(seg, []), key=lambda item: item[0])
        if len(nodes) < 2:
            raise RuntimeError(
                f"Insufficient primary nodes in segment {seg} for held-out h={h_test}"
            )
        hs = [it[0] for it in nodes]
        es = [it[1] for it in nodes]
        ms = [it[2] for it in nodes]
        if not (hs[0] <= h_test <= hs[-1]):
            raise RuntimeError(
                f"Held-out field h={h_test} outside segment nodes [{hs[0]}, {hs[-1]}]"
            )
        e_interp = float(np.interp(h_test, hs, es))
        m_interp = float(np.interp(h_test, hs, ms))
        ref = refs_by_h[h_test]
        tgt = target_branch_for_segment(seg, h_test)
        e_exact = ref["e_qsl"] if tgt == "qsl_branch" else ref["e_pol"]
        m_exact = ref["m_qsl"] if tgt == "qsl_branch" else ref["m_pol"]
        reports.append(
            {
                "h": float(h_test),
                "segment_id": seg,
                "target_branch": tgt,
                "e_interp": e_interp,
                "e_exact": float(e_exact),
                "abs_err_energy": abs(e_interp - float(e_exact)),
                "m_interp": m_interp,
                "m_exact": float(m_exact),
                "abs_err_magnetization": abs(m_interp - float(m_exact)),
            }
        )
    return reports


def _atomic_write_text(dest: Path, text: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{dest.name}.", dir=dest.parent)
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, dest)
    finally:
        tmp_path.unlink(missing_ok=True)


def run_campaign(
    *,
    repo_root: Path,
    h_grid: tuple[float, ...],
    heldout_fields: tuple[float, ...],
    seeds: tuple[int, ...],
    methods: tuple[str, ...],
    max_map_evaluations: int,
    workers: int,
    out_json: Path,
    out_dat: Path,
    out_manifest: Path,
) -> dict[str, Any]:
    """Execute the complete paired Wave 4 benchmark campaign and write ACID artifacts."""
    torch.set_num_threads(1)
    source_sha = _git_head_sha(repo_root)
    git_dirty = _git_is_dirty(repo_root)
    backend = TorchBackend(device="cpu")

    refs_primary = {h: _compute_reference_endpoints(h, backend) for h in h_grid}
    refs_heldout = {h: _compute_reference_endpoints(h, backend) for h in heldout_fields}

    tasks = []
    for h in h_grid:
        ref = refs_primary[h]
        st = ref["base_state"]
        for seed in seeds:
            tasks.append(
                (
                    float(h),
                    int(seed),
                    ref["e_qsl"],
                    ref["e_pol"],
                    st.U,
                    st.V,
                    st.lambdas,
                    source_sha,
                    git_dirty,
                    methods,
                    max_map_evaluations,
                )
            )

    all_runs: list[dict[str, Any]] = []
    if workers <= 1:
        for t in tasks:
            all_runs.extend(_run_single_field_seed_task(t))
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
            for chunk in pool.map(_run_single_field_seed_task, tasks):
                all_runs.extend(chunk)

    heldout_report = compute_heldout_interpolation_errors(all_runs, refs_heldout, heldout_fields)

    segments_order = ("qsl_ground_state", "transition_spinodal_excluded", "polarized_ground_state")
    summary_rows: list[dict[str, Any]] = []
    for seg in segments_order:
        for method in methods:
            sub = [r for r in all_runs if r["segment_id"] == seg and r["solver"] == method]
            if not sub:
                continue
            n_tot = len(sub)
            n_conv = sum(1 for r in sub if r["converged"])
            n_tgt = sum(
                1
                for r in sub
                if r["converged"] and r["branch_id"] == target_branch_for_segment(seg, r["h"])
            )
            p_conv, w_lo, w_hi = wilson_ci_95(n_conv, n_tot)
            p_tgt, t_lo, t_hi = wilson_ci_95(n_tgt, n_tot)
            all_evals = sorted(r["map_evaluations"] for r in sub)
            tgt_evals = sorted(
                r["map_evaluations"]
                for r in sub
                if r["converged"] and r["branch_id"] == target_branch_for_segment(seg, r["h"])
            )
            med_all = float(statistics.median(all_evals))
            med_tgt = float(statistics.median(tgt_evals)) if tgt_evals else None
            summary_rows.append(
                {
                    "segment_id": seg,
                    "solver": method,
                    "n_trials": n_tot,
                    "n_converged": n_conv,
                    "n_target_branch": n_tgt,
                    "p_conv": p_conv,
                    "wilson_conv_lo": w_lo,
                    "wilson_conv_hi": w_hi,
                    "p_target": p_tgt,
                    "wilson_tgt_lo": t_lo,
                    "wilson_tgt_hi": t_hi,
                    "median_evals_all": med_all,
                    "median_evals_target": med_tgt,
                }
            )

    dataset: dict[str, Any] = {
        "schema_version": 1,
        "publication_status": "draft",
        "protocol_id": PROTOCOL_ID,
        "provenance": {
            "source_commit": source_sha,
            "protocol_commit": source_sha,
            "reproduction_command": "PYTHONPATH=src .venv/bin/python scripts/m1_6/run_wave4_paired_campaign.py",
            "h_units": "componentwise_[111]_in_units_of_|K|_with_|K|=1",
            "initial_state_distribution": (
                "algebraic_unverified: Gaussian perturbation delta=0.15 around segment "
                "reference state via deterministic per-(h,seed) SeedSequence"
            ),
            "residual_definition": (
                "max(||Delta U||_inf, ||Delta V||_inf) < 1e-10 and ||g||_inf < 1e-10 "
                "within max_map_evaluations=200 on 16x16 BZ mesh"
            ),
            "solver_configs": {
                m: solver_config_dict(m, max_map_evaluations=max_map_evaluations) for m in methods
            },
        },
        "seeds": list(seeds),
        "h_grid": list(h_grid),
        "heldout_midpoints": list(heldout_fields),
        "heldout_interpolation_report": heldout_report,
        "summary_by_segment_and_solver": summary_rows,
        "runs": all_runs,
    }

    json_text = json.dumps(dataset, separators=(",", ":"), allow_nan=False) + "\n"
    _atomic_write_text(out_json, json_text)
    json_sha256 = hashlib.sha256(out_json.read_bytes()).hexdigest()

    # Compact ACID Layer-1 summary table (.dat)
    now_iso = datetime.datetime.now(datetime.timezone.utc).isoformat()
    dat_lines = [
        f"# Protocol: {PROTOCOL_ID}",
        f"# Generated: {now_iso}",
        f"# SourceCommit: {source_sha} (git_dirty={git_dirty})",
        "# FieldUnits: componentwise_[111] h_x=h_y=h_z=h in units of |K|=1; K=-1; 16x16 BZ",
        "# StoppingRule: tol_correlator=1e-10, tol_gauge=1e-10, max_map_evaluations=200",
        "# DatasetJSONSHA256: " + json_sha256,
        "# section=summary_by_segment_and_solver",
        "# segment_id solver n_trials n_conv p_conv wilson95_lo wilson95_hi n_target p_target med_evals_all med_evals_target",
    ]
    for row in summary_rows:
        med_t = (
            f"{row['median_evals_target']:.1f}" if row["median_evals_target"] is not None else "NA"
        )
        dat_lines.append(
            f"{row['segment_id']} {row['solver']} {row['n_trials']} {row['n_converged']} "
            f"{row['p_conv']:.4f} {row['wilson_conv_lo']:.4f} {row['wilson_conv_hi']:.4f} "
            f"{row['n_target_branch']} {row['p_target']:.4f} {row['median_evals_all']:.1f} {med_t}"
        )
    dat_lines.append("# section=heldout_interpolation_report")
    dat_lines.append(
        "# h segment_id target_branch e_interp e_exact abs_err_energy m_interp m_exact abs_err_mag"
    )
    for rep in heldout_report:
        dat_lines.append(
            f"{rep['h']:.3f} {rep['segment_id']} {rep['target_branch']} "
            f"{rep['e_interp']:.10f} {rep['e_exact']:.10f} {rep['abs_err_energy']:.3e} "
            f"{rep['m_interp']:.8f} {rep['m_exact']:.8f} {rep['abs_err_magnetization']:.3e}"
        )
    _atomic_write_text(out_dat, "\n".join(dat_lines) + "\n")

    manifest_doc = {
        "schema_version": 1,
        "protocol_id": PROTOCOL_ID,
        "generated_utc": now_iso,
        "source_commit": source_sha,
        "publication_status": "draft",
        "artifacts": {
            "raw_json": {
                "path": str(out_json.relative_to(repo_root))
                if out_json.is_relative_to(repo_root)
                else out_json.name,
                "sha256": json_sha256,
                "size_bytes": out_json.stat().st_size,
                "total_runs": len(all_runs),
            },
            "summary_dat": {
                "path": str(out_dat.relative_to(repo_root))
                if out_dat.is_relative_to(repo_root)
                else out_dat.name,
                "sha256": hashlib.sha256(out_dat.read_bytes()).hexdigest(),
                "size_bytes": out_dat.stat().st_size,
            },
        },
        "heldout_max_abs_err_energy": max(r["abs_err_energy"] for r in heldout_report),
        "heldout_max_abs_err_magnetization": max(
            r["abs_err_magnetization"] for r in heldout_report
        ),
    }
    _atomic_write_text(out_manifest, yaml.safe_dump(manifest_doc, sort_keys=False))
    return dataset


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run locked M3.4 Wave 4 paired solver campaign")
    parser.add_argument("--workers", type=int, default=min(10, os.cpu_count() or 1))
    parser.add_argument(
        "--quick", action="store_true", help="Run tiny 2-seed smoke grid to temp paths"
    )
    parser.add_argument(
        "--out-json",
        type=Path,
        default=Path("data/raw/m1_6/wave4_paired_solver_grid_v1.json"),
    )
    parser.add_argument(
        "--out-dat",
        type=Path,
        default=Path("data/processed/benchmarks/m1_6/wave4_paired_scorecard.dat"),
    )
    parser.add_argument(
        "--out-manifest",
        type=Path,
        default=Path("data/manifests/wave4_paired_solver_grid_v1.yaml"),
    )
    args = parser.parse_args(argv)
    repo_root = Path(__file__).resolve().parents[2]

    h_grid: tuple[float, ...]
    heldout: tuple[float, ...]
    seeds: tuple[int, ...]
    if args.quick:
        h_grid = (0.0, 0.10, 0.20, 0.30, 0.60)
        heldout = (0.05, 0.45)
        seeds = (0, 1)
    else:
        h_grid = H_GRID_PRIMARY
        heldout = HELDOUT_QSL_FIELDS + HELDOUT_POL_FIELDS
        seeds = tuple(range(50))

    dataset = run_campaign(
        repo_root=repo_root,
        h_grid=h_grid,
        heldout_fields=heldout,
        seeds=seeds,
        methods=SOLVER_METHODS,
        max_map_evaluations=MAX_MAP_EVALUATIONS,
        workers=args.workers,
        out_json=repo_root / args.out_json if not args.out_json.is_absolute() else args.out_json,
        out_dat=repo_root / args.out_dat if not args.out_dat.is_absolute() else args.out_dat,
        out_manifest=repo_root / args.out_manifest
        if not args.out_manifest.is_absolute()
        else args.out_manifest,
    )
    print(f"Completed Wave 4 campaign: {len(dataset['runs'])} paired runs written.")
    for rep in dataset["heldout_interpolation_report"]:
        print(
            f"  Held-out h={rep['h']:.3f} ({rep['segment_id']}): "
            f"|dE|={rep['abs_err_energy']:.3e}, |dm|={rep['abs_err_magnetization']:.3e}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
