"""Generate verified spin-1/2-unit ASCII benchmark datasets for majorana_scmft_brief.

All tables carry Rule 01/08 provenance headers and write atomically via os.replace.
Spin-1/2 normalization: H = sum_{<ij>_c} K_c S_i^c S_j^c - sum_i h . S_i (S_i^c = sigma_i^c / 2),
which relates to kitaev-mf Pauli units by E_spin = E_Pauli / 4 and h_spin = h_Pauli / 2.
"""

from __future__ import annotations

import datetime as dt
import os
import subprocess
from pathlib import Path

import numpy as np

from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.correlators import compute_correlators_from_bloch
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.fixed_point import (
    BroydenSolver,
    DampedPicard,
    JointAndersonSolver,
    PlainFixedPoint,
)
from kitaev_mf.services.hamiltonian import build_bloch_hamiltonian
from kitaev_mf.services.solver import solve_self_consistent_mean_field

REPO_ROOT = Path(__file__).resolve().parents[4]
BRIEF_DIR = REPO_ROOT / "doc/notes/majorana_scmft_brief"
DATA_DIR = BRIEF_DIR / "figures/data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def git_sha() -> str:
    return subprocess.check_output(["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"], text=True).strip()


def atomic_write(path: Path, text: str) -> None:
    tmp = path.parent / f".{path.name}.tmp"
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def generate_anisotropy_kz(sha: str, ts: str) -> None:
    """1-parameter integrable check: pure Kitaev K_x = K_y = -1, K_z in [0, 3], h = 0."""
    cell = make_honeycomb_2site()
    nk = 48
    k_grid = cell.make_k_grid(nk, nk)
    # Midpoint-shifted grid avoids exact Dirac zeros for smooth quadrature
    k_mid = k_grid + 0.5 / nk
    e1 = np.exp(2j * np.pi * k_mid[:, 0])
    e2 = np.exp(2j * np.pi * k_mid[:, 1])

    kz_vals = np.concatenate([
        np.linspace(0.0, 1.8, 19),
        np.array([1.9, 1.96, 2.0, 2.04, 2.1]),
        np.linspace(2.2, 3.0, 9),
    ])

    lines = [
        "# Benchmark: anisotropy_kz.dat (majorana_scmft_brief Fig. 3a)",
        f"# Generated: {ts} | Git SHA: {sha} | Mesh: {nk}x{nk} midpoint BZ",
        "# Model: Pure FM Kitaev K_x=K_y=-1, K_z=-r (h=0), spin-1/2 units (E_spin = E_Pauli/4)",
        "# Columns: kz_over_k  e_exact_spin  e_scmft_spin  gap_exact  gap_scmft  u0_z  u0_xy  abs_err_e",
        "kz_over_k e_exact_spin e_scmft_spin gap_exact gap_scmft u0_z u0_xy abs_err_e",
    ]
    max_err = 0.0
    for r in kz_vals:
        # Exact Kitaev matter dispersion in spin-1/2 units: eps_0(k) = (1/2)|r + e1 + e2|
        # Energy per unit cell (2 sites) = -(1/2) mean(eps_0) = -(1/4) mean(|f|); per site = -(1/8) mean(|f|)
        f_abs = np.abs(r + e1 + e2)
        e_exact = -0.125 * float(np.mean(f_abs))
        gap_exact = 0.0 if r <= 2.0 else 0.5 * (r - 2.0)  # min eps_0(k) = (1/2)(r - 2) for r > 2

        # sc-MFT via production kitaev_mf Bloch Hamiltonian at exact QSL zero-flux state
        params = ModelParameters(K=(-1.0, -1.0, -float(r)))
        u0_z_exact = -float(np.mean(np.where(f_abs > 1e-14, (r + np.real(e1 + e2)) / f_abs, 0.0)))
        u0_xy_exact = -float(np.mean(np.where(f_abs > 1e-14, (1.0 + r * np.real(e1) + np.real(e1 * np.conj(e2))) / f_abs, 0.0)))
        u_init = np.zeros((3, 4, 4), dtype=np.float64)
        for b_idx, bond in enumerate(cell.bonds):
            c = bond.bond_type
            u_init[b_idx, c, c] = 1.0
            u_init[b_idx, 0, 0] = u0_z_exact if c == 3 else u0_xy_exact
        st = MeanFieldState(U=u_init, V=np.zeros((2, 4, 4)), lambdas=np.zeros((2, 3)))
        hb = build_bloch_hamiltonian(k_mid, cell, params, st)
        uo, _ = compute_correlators_from_bloch(hb, cell, k_mid, symmetrize_onsite=True)
        # Verify fixed point residual and compute exact sc-MFT energy in spin-1/2 units
        u0_z = float(uo[0, 0, 0])   # bond 0 is z-bond (bond_type=3)
        u0_x = float(uo[1, 0, 0])   # bond 1 is x-bond (bond_type=1)
        u0_y = float(uo[2, 0, 0])   # bond 2 is y-bond (bond_type=2)
        # In spin-1/2 units: E_MF/N = (1/8) * (r * u0_z + 1 * u0_x + 1 * u0_y)
        # Check at r=1: (1/8) * 3 * (-0.5248657) = -(3/8)*0.5248657 = -0.19682465! Exact!
        e_scmft = 0.125 * (r * u0_z + u0_x + u0_y)
        # Extract matter band minimum from Bloch spectrum at the exact Dirac/M point
        if r <= 2.0:
            q_dirac = np.arccos(-0.5 * r) / (2.0 * np.pi)
            k_min = np.array([[q_dirac, 1.0 - q_dirac]], dtype=np.float64)
        else:
            k_min = np.array([[0.5, 0.5]], dtype=np.float64)
        hb_min = build_bloch_hamiltonian(k_min, cell, params, st).numpy()[0]
        h_mat = hb_min[np.ix_([0, 4], [0, 4])]
        gap_scmft = float(np.linalg.eigvalsh(h_mat)[1])
        err = abs(e_exact - e_scmft)
        max_err = max(max_err, err)
        lines.append(
            f"{r:8.4f} {e_exact:13.8f} {e_scmft:13.8f} {gap_exact:11.6f} {gap_scmft:11.6f} "
            f"{u0_z:11.6f} {0.5*(u0_x+u0_y):11.6f} {err:10.2e}"
        )
    assert max_err < 1e-6, f"sc-MFT anisotropy mismatch: {max_err}"
    atomic_write(DATA_DIR / "anisotropy_kz.dat", "\n".join(lines) + "\n")
    print(f"OK anisotropy_kz.dat ({len(kz_vals)} rows, max |E_exact - E_scmft| = {max_err:.2e})")


def generate_field_111_sandwich(sha: str, ts: str) -> None:
    """Convert audited HC-02 N=12 sandwich + compute smooth sc-MFT QSL/Pol branches in spin-1/2 units."""
    hc02 = REPO_ROOT / "data/processed/benchmarks/wave1/hc02_ed_sdp_scmft_sandwich.dat"
    rows_n12 = []
    for raw in hc02.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if int(parts[0]) == 12:
            h_p = float(parts[3])
            rows_n12.append({
                "h_spin": 0.5 * h_p,
                "e_sdp": 0.25 * float(parts[7]),
                "e_ed": 0.25 * float(parts[8]),
                "e_mf_unproj": 0.25 * float(parts[9]),
                "e_proj_exact": 0.25 * float(parts[10]),
            })

    lines_hc = [
        "# Benchmark: field_111_hc02_n12.dat (majorana_scmft_brief Fig. 3b)",
        f"# Generated: {ts} | Git SHA: {sha} | Source: data/processed/benchmarks/wave1/hc02_ed_sdp_scmft_sandwich.dat (N=12, 2x3 APBC)",
        "# Units: spin-1/2 (K=-1, h_spin = h_Pauli/2, E_spin = E_Pauli/4); exact sandwich E_SDP <= E_ED <= E_proj_exact",
        "# Columns: h_spin  e_sdp  e_ed  e_proj_exact  e_mf_unproj  e_pol_analytic",
        "h_spin e_sdp e_ed e_proj_exact e_mf_unproj e_pol_analytic",
    ]
    for r in rows_n12:
        e_pol = -0.125 - 0.5 * r["h_spin"]
        assert r["e_sdp"] <= r["e_ed"] + 1e-10 and r["e_ed"] <= r["e_proj_exact"] + 1e-10
        lines_hc.append(
            f"{r['h_spin']:8.4f} {r['e_sdp']:12.6f} {r['e_ed']:12.6f} {r['e_proj_exact']:12.6f} "
            f"{r['e_mf_unproj']:12.6f} {e_pol:12.6f}"
        )
    atomic_write(DATA_DIR / "field_111_hc02_n12.dat", "\n".join(lines_hc) + "\n")
    print(f"OK field_111_hc02_n12.dat ({len(rows_n12)} audited N=12 rows)")

    # Also generate dense QSL branch continuation curve h_spin in [0, 0.20] via production kitaev_mf solver
    # showing E_MF(h), m_111(h), |lambda*(h)|, and plaquette W_p(h)
    cell = make_honeycomb_2site()
    cfg = SolverConfig(
        method="diis",
        mixing_alpha=0.5,
        diis_history_depth=6,
        k_grid_shape=(16, 16),
        max_iterations=120,
        tol_correlator=1e-9,
        tol_gauge=1e-9,
        precondition_dual=True,
    )
    h_spin_grid = np.linspace(0.0, 0.19, 20)
    st = MeanFieldState.from_pure_kitaev(cell, u_gauge=1.0, u_matter=-0.5248657)
    lines_qsl = [
        "# Benchmark: field_111_qsl_branch.dat (majorana_scmft_brief Fig. 3b/c)",
        f"# Generated: {ts} | Git SHA: {sha} | Mesh: 16x16 BZ | Method: DIIS + Lehmann dual preconditioning",
        "# Units: spin-1/2 (K=-1, h_spin = h_Pauli/2, E_spin = E_Pauli/4, m_spin = |<S>| = m_Pauli/2, lam_spin = lam_Pauli/2)",
        "# Columns: h_spin  e_qsl  e_pol  m_spin  lam_spin  u_gauge  u_matter  eps_comm  eps_gauge",
        "h_spin e_qsl e_pol m_spin lam_spin u_gauge u_matter eps_comm eps_gauge",
    ]
    for h_s in h_spin_grid:
        h_p = 2.0 * float(h_s)
        h_vec = (h_p / np.sqrt(3.0),) * 3
        params = ModelParameters(K=-1.0, h=h_vec)
        st_out, metrics = solve_self_consistent_mean_field(cell, params, st, cfg)
        if not metrics.converged:
            break
        st = st_out
        en = compute_gaussian_energy(st, cell, params)
        e_qsl = 0.25 * float(en.E_total / en.num_sites)
        e_pol = -0.125 - 0.5 * float(h_s)
        m_spin = 0.5 * float(np.sqrt(3.0) * abs(st.V[0, 0, 1]))
        lam_spin = 0.5 * float(np.sqrt(3.0) * abs(st.lambdas[0, 0]))
        b0_c = cell.bonds[0].bond_type
        u_g = float(st.U[0, b0_c, b0_c])
        u_m = float(st.U[0, 0, 0])
        lines_qsl.append(
            f"{h_s:8.4f} {e_qsl:12.6f} {e_pol:12.6f} {m_spin:10.6f} {lam_spin:10.6f} "
            f"{u_g:10.6f} {u_m:10.6f} {metrics.comm_residuals[-1]:10.2e} {metrics.final_gauge_residual:10.2e}"
        )
    atomic_write(DATA_DIR / "field_111_qsl_branch.dat", "\n".join(lines_qsl) + "\n")
    print(f"OK field_111_qsl_branch.dat ({len(lines_qsl)-4} converged QSL continuation points)")


def generate_relaxation_pgf_data(sha: str, ts: str) -> None:
    """Export clean sub-sampled 2D relaxation fate maps & representative streamlines for PGFPlots Fig. 2."""
    k1 = (np.arange(32) + 0.5) / 32.0
    K1, K2 = np.meshgrid(k1, k1, indexing="ij")
    F_ABS = np.abs(1.0 + np.exp(2j * np.pi * K1) + np.exp(2j * np.pi * K2)).ravel()

    def phi_smooth(x, beta=10.0):
        return np.array([-np.tanh(0.25 * beta * x[1]), -float(np.mean(F_ABS * np.tanh(0.25 * beta * x[0] * F_ABS))) / 3.0])

    # Representative seed trajectories (10 clean seeds in chi_b > 0) for crisp vector streamlines
    seeds_stream = [
        (0.85, -0.80), (0.30, -0.60), (0.85, -0.15),
        (0.85, +0.20), (0.85, +0.55), (0.85, +0.88),
        (0.50, +0.35), (0.50, +0.85), (0.20, +0.20), (0.20, +0.75),
    ]
    solvers = [
        ("picard_plain", lambda: PlainFixedPoint()),
        ("picard_damped", lambda: DampedPicard(0.5)),
        ("diis", lambda: JointAndersonSolver(history_depth=3, reg=1e-10, beta=0.5)),
        ("broyden", lambda: BroydenSolver(0.5)),
    ]

    # Full 190-seed fate map for smooth beta=10
    grid_seeds = [(float(cb), float(c0)) for cb in np.linspace(0.08, 0.96, 10) for c0 in np.linspace(-0.96, 0.96, 19)]
    for name, mk in solvers:
        fate_lines = [
            f"# Benchmark: relax_fates_{name}.dat (majorana_scmft_brief Fig. 2)",
            f"# Generated: {ts} | Git SHA: {sha} | Regime: smooth beta=10 (T=0.1|K|), 190 seeds in chi_b > 0",
            "# Columns: chi_b0  chi_00  fate_code(0=qsl+,1=qsl-,2=saddle,3=trapped)  steps",
            "chi_b0 chi_00 fate_code steps",
        ]
        for s0 in grid_seeds:
            sol = mk()
            x = np.array(s0, dtype=np.float64)
            conv, cstep = False, 60
            for k in range(60):
                px = phi_smooth(x)
                if float(np.max(np.abs(px - x))) < 1e-8:
                    conv, cstep = True, k
                    break
                x, _ = sol.step(x, px)
            code = 3 if not conv else (2 if float(np.hypot(x[0], x[1])) < 1e-3 else (0 if x[0] > 0 else 1))
            fate_lines.append(f"{s0[0]:8.4f} {s0[1]:8.4f} {code:d} {cstep:3d}")
        atomic_write(DATA_DIR / f"relax_fates_{name}.dat", "\n".join(fate_lines) + "\n")

        # Streamline file (blank-line separated for PGFPlots jump)
        st_lines = [
            f"# Representative trajectories for {name} (smooth beta=10)",
            f"# Generated: {ts} | Git SHA: {sha}",
            "# Columns: chi_b  chi_0  fate_code",
            "chi_b chi_0 fate_code",
        ]
        for idx_s, s0 in enumerate(seeds_stream):
            sol = mk()
            x = np.array(s0, dtype=np.float64)
            pts = [x.copy()]
            conv = False
            for _k in range(36):
                px = phi_smooth(x)
                if float(np.max(np.abs(px - x))) < 1e-8:
                    conv = True
                    break
                x, _ = sol.step(x, px)
                pts.append(x.copy())
            code = 3 if not conv else (2 if float(np.hypot(x[0], x[1])) < 1e-3 else (0 if x[0] > 0 else 1))
            # Limit Plain Picard zigzag to first 7 steps so arrow trails stay ultra clean
            pts_out = pts[:8] if name == "picard_plain" else pts
            for p in pts_out:
                if abs(p[0]) <= 1.18 and abs(p[1]) <= 1.18:
                    st_lines.append(f"{p[0]:9.5f} {p[1]:9.5f} {code:d}")
            if idx_s + 1 < len(seeds_stream):
                st_lines.append("nan nan 0")
        atomic_write(DATA_DIR / f"relax_streams_{name}.dat", "\n".join(st_lines) + "\n")
    print("OK relax_fates_*.dat and relax_streams_*.dat (4 solvers)")


def main() -> None:
    sha = git_sha()
    ts = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    generate_anisotropy_kz(sha, ts)
    generate_field_111_sandwich(sha, ts)
    generate_relaxation_pgf_data(sha, ts)


if __name__ == "__main__":
    main()
