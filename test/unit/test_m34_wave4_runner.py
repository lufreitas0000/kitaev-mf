"""Unit and integration smoke tests for the locked M3.4 Wave 4 paired solver runner."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

import numpy as np

from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.infra.linalg_backend import TorchBackend
from kitaev_mf.services.seeds import add_controlled_perturbation, make_qsl_seed
from kitaev_mf.services.solver import solve_self_consistent_mean_field
from scripts.m1_6.run_wave4_paired_campaign import run_campaign


def _load_website_validator() -> Any:
    validator_path = Path(
        "/home/lu/Projects/admin/personal-website/scripts/validate_kmf_solver_grid.py"
    )
    spec = importlib.util.spec_from_file_location("validate_kmf_solver_grid", validator_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_max_map_evaluations_hard_cap_across_solvers() -> None:
    """Enforce hard max_map_evaluations budget on both Picard and inner-GMRES JFNK."""
    cell = make_honeycomb_2site()
    backend = TorchBackend(device="cpu")
    params = ModelParameters(K=-1.0, h=(0.15, 0.15, 0.15))
    rng = np.random.default_rng(7)
    seed_state = add_controlled_perturbation(make_qsl_seed(cell), 0.25, rng)

    for method in ("picard", "jfnk"):
        cfg = SolverConfig(
            k_grid_shape=(8, 8),
            max_iterations=50,
            max_map_evaluations=10,
            tol_correlator=1e-12,
            tol_gauge=1e-12,
            method=method,
        )
        _, metrics = solve_self_consistent_mean_field(cell, params, seed_state, cfg, backend)
        assert not metrics.converged
        assert 1 <= len(metrics.residual_history) <= metrics.map_evaluations
        assert metrics.map_evaluations <= 10


def test_quick_paired_campaign_produces_valid_grid_and_identical_initial_ids(
    tmp_path: Path,
) -> None:
    """Smoke-run a 2-seed paired campaign and validate schema, pairing, and held-out errors."""
    repo_root = Path(__file__).resolve().parents[2]
    out_json = tmp_path / "wave4_smoke.json"
    out_dat = tmp_path / "wave4_smoke.dat"
    out_manifest = tmp_path / "wave4_smoke.yaml"

    dataset = run_campaign(
        repo_root=repo_root,
        h_grid=(0.0, 0.10, 0.20, 0.30, 0.60),
        heldout_fields=(0.05, 0.45),
        seeds=(0, 1),
        methods=("fp", "picard", "diis", "broyden", "jfnk"),
        max_map_evaluations=200,
        workers=1,
        out_json=out_json,
        out_dat=out_dat,
        out_manifest=out_manifest,
    )
    assert out_json.is_file() and out_dat.is_file() and out_manifest.is_file()
    assert len(dataset["runs"]) == 5 * 2 * 5

    # Every solver at fixed (h, seed) must receive bit-identical initial_state_id
    by_pair: dict[tuple[float, int], set[str]] = {}
    for run in dataset["runs"]:
        by_pair.setdefault((run["h"], run["seed"]), set()).add(run["initial_state_id"])
        assert 1 <= len(run["residual_history"]) <= run["map_evaluations"] <= 200
        assert run["history_origin"] == "raw"
    assert all(len(ids) == 1 for ids in by_pair.values())

    validator = _load_website_validator()
    validator.validate_grid(dataset)
