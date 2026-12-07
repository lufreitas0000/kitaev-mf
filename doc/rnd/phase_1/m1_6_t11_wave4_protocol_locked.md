---
id: RND-P1-M1.6-T11-W4-LOCKED
title: "Wave 4 — Locked M3.4 Paired Nonlinear-Solver Protocol"
phase: 1
milestone: M3.4
status: locked_by_pi
locked_date: "2026-12-07"
locked_by: "⭐ PI (Lu Freitas)"
---

# Wave 4 — Locked M3.4 Paired Nonlinear-Solver Protocol

This document records the owner-locked experimental protocol for **Scientific Gate M3.4**
(`personal-website` `PROJECT_STATE.yaml` + `KITAEV_MF_SOLVER_DATA_CONTRACT.md`), superseding the
open `TODO(Lu)` placeholders in the earlier W1 draft
[`m1_6_t11_wave4_paired_solver_protocol_draft.md`](./m1_6_t11_wave4_paired_solver_protocol_draft.md).

## 1. Locked Model, Field Normalization, and Segment Partition

- **Model:** Ferromagnetic isotropic Kitaev honeycomb ($K_x = K_y = K_z = -1.0$, 2-site unit cell, periodic Monkhorst–Pack mesh).
- **Magnetic field units:** Componentwise $[111]$ Zeeman field $\mathbf{h} = (h, h, h)$ in units of $|K| = 1$ (so $\|\mathbf{h}\|_2 = \sqrt{3}\,h$).
- **Primary grid (`21` points):** `h_grid = [0.00, 0.05, 0.10, ..., 1.00]`.
- **Segment partition & spinodal exclusion:**
  - `qsl_ground_state`: $h \in [0.00, 0.15]$ (`0.00, 0.05, 0.10, 0.15`; lies strictly below the first-order crossing at $h_c \approx 0.192$).
  - `transition_spinodal_excluded`: $h \in (0.18, 0.26)$ (`0.20, 0.25`; straddles the first-order crossing and the metastable QSL spinodal near $h \approx 0.24$; excluded from held-out linear interpolation).
  - `polarized_ground_state`: $h \in [0.30, 1.00]$ (`0.30, 0.35, ..., 1.00`).
- **Held-out interior midpoints (`5` points):**
  - QSL segment: `h in [0.025, 0.075, 0.125]`.
  - Polarized segment: `h in [0.425, 0.725]`.

## 2. Locked Paired Cohort, Solvers, and Acceptance Mechanics

- **Brillouin-zone mesh & precision:** `k_grid_shape = (16, 16)`, double precision (`float64` / `complex128`), `skew_mode = "retract_step"`, `precondition_dual = False`.
- **Solvers (`5` methods):**
  1. `fp` (`PlainFixedPoint`, unmixed Picard, `lambda_step = 0.2`),
  2. `picard` (`DampedPicard`, `mixing_alpha = 0.5`, `lambda_step = 0.2`),
  3. `diis` (`JointAndersonSolver`, `history_depth = 6`, `reg = 1e-12`, `beta = 0.5`, `lambda_step = 0.2`),
  4. `broyden` (`BroydenSolver`, `broyden_alpha = 0.5`, `lambda_step = 0.2`),
  5. `jfnk` (`JFNKSolver`, `gmres_tol = 1e-4`, `gmres_maxiter = 15`, `eps_fd = 1e-7`, `lambda_step = 0.2`).
- **Stopping rule & budget cap:**
  - Converged iff $\max(\|\Delta U\|_\infty, \|\Delta V\|_\infty) < 10^{-10}$ **and** $\|g\|_\infty < 10^{-10}$, within `max_iterations = 200` and hard map-evaluation cap `max_map_evaluations = 200` (enforced across outer and inner JFNK GMRES / line-search evaluations).
- **Paired initial-state ensemble:**
  - `50` seeds (`0..49`) per field point.
  - Population: `algebraic_unverified` Gaussian perturbation `delta = 0.15` applied around the segment reference state (`qsl_ref` for $h \le 0.20$, `pol_ref` for $h \ge 0.25$) using deterministic per-`(h, seed)` `np.random.SeedSequence`, materialized once via `PairedCase.from_state` so all 5 solvers receive bit-identical `(U, V, lambdas)` arrays sharing `initial_state_id`.
- **Uncertainty & branch oracle:**
  - Convergence probabilities reported with 95% Wilson score confidence intervals (`validate_kmf_solver_grid.wilson_interval`).
  - Independent unperturbed `diis` reference endpoints `(qsl_ref, pol_ref)` classify converged runs into `qsl_branch` (`|E - E_qsl| < 1e-6` and `|U00| > 0.1`), `polarized_branch` (`|E - E_pol| < 1e-6` and `||m| - 1| < 1e-3`), or `other_stationary`. Non-converged runs record `branch_id = "nonconverged"` with explicit failure categorization (`divergence`, `oscillation`, `stagnation`, `iteration_cap`, `numerical_error`).

## 3. Epistemic Boundary (`draft` -> `reviewed`, Signed Off 2026-12-07)

On **2026-12-07**, following review of the `5,250`-run paired scorecard (`data/processed/benchmarks/m1_6/wave4_paired_scorecard.dat`) and held-out interior interpolation errors (`max |dE| = 8.594e-4`, `max |dm| = 1.983e-3` in `qsl_ground_state`; `max |dE| = 5.107e-15`, `max |dm| = 2.887e-15` in `polarized_ground_state`), `⭐ PI` approved the held-out thresholds and signed off promotion of `data/raw/m1_6/wave4_paired_solver_grid_v1.json` (git-ignored Layer 2) and `data/manifests/wave4_paired_solver_grid_v1.yaml` from `"draft"` to **`"reviewed"`**. Public website interpolation widget activation remains gated cleanly on the website M3.4 verification check.
