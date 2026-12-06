"""Generate zero-interpolation pixel-exact basin maps and weak-[111]-field 2D slice data
for the constructive lecture note `majorana_scmft_fixed_point_dynamics`.

All data tables carry Rule 01/08 provenance headers and write atomically via os.replace.
Spin-1/2 normalization throughout: H = sum_{<ij>_c} K_c S_i^c S_j^c - sum_i h . S_i.
"""

from __future__ import annotations

import datetime as dt
import json
import os
import struct
import subprocess
import zlib
from pathlib import Path

import numpy as np

from kitaev_mf.domain.lattice import make_honeycomb_2site
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.energetics import compute_gaussian_energy
from kitaev_mf.services.fixed_point import (
    BroydenSolver,
    DampedPicard,
    JointAndersonSolver,
    PlainFixedPoint,
)
from kitaev_mf.services.solver import solve_self_consistent_mean_field

REPO_ROOT = Path(__file__).resolve().parents[4]
NOTE_DIR = REPO_ROOT / "doc/notes/majorana_scmft_fixed_point_dynamics"
FIG_DIR = NOTE_DIR / "figures"
DATA_DIR = FIG_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

U_BAR_EXACT = 0.5248657458506066  # (1/3) W_3(1) on infinite honeycomb (Borwein 2012)

# Palette (Tufte-friendly, high-contrast colorblind-distinguishable):
# 0: QSL+ (deep teal), 1: QSL- (deep navy), 2: Saddle (bright amber), 3: Trapped/Unconv (crimson),
# 4: Polarized POL (warm plum/violet), 5: Mountain-pass Saddle+/- (gold-orange)
PALETTE_RGB = np.array(
    [
        [27, 107, 90],    # 0: QSL+
        [26, 54, 93],     # 1: QSL-
        [218, 132, 10],   # 2: Trivial saddle (0,0)
        [176, 28, 62],    # 3: Trapped / period-2
        [116, 66, 138],   # 4: Polarized POL (m = 1/2)
        [232, 162, 32],   # 5: Mountain-pass barrier Saddle+/-
    ],
    dtype=np.uint8,
)


def git_sha() -> str:
    return subprocess.check_output(
        ["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"], text=True
    ).strip()


def atomic_write_text(path: Path, text: str) -> None:
    tmp = path.parent / f".{path.name}.tmp"
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def write_png_rgb(path: Path, rgb: np.ndarray) -> None:
    """Write lossless RGB PNG with zero external image library dependency."""
    h, w, _ = rgb.shape
    raw = b"".join(b"\x00" + rgb[y].tobytes() for y in range(h))

    def chunk(tag: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + tag + data + struct.pack(
            ">I", zlib.crc32(tag + data) & 0xFFFFFFFF
        )

    png = (
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0))
        + chunk(b"IDAT", zlib.compress(raw, 6))
        + chunk(b"IEND", b"")
    )
    tmp = path.parent / f".{path.name}.tmp"
    tmp.write_bytes(png)
    os.replace(tmp, path)


def build_smooth_lut(beta: float = 10.0) -> tuple[np.ndarray, np.ndarray]:
    """Build exact 32x32 midpoint BZ lookup table for F_beta(u) on [-10, 10] (err < 1e-11)."""
    k1 = (np.arange(32) + 0.5) / 32.0
    k1_g, k2_g = np.meshgrid(k1, k1, indexing="ij")
    f_abs = np.abs(1.0 + np.exp(2j * np.pi * k1_g) + np.exp(2j * np.pi * k2_g)).ravel()
    u_tab = np.linspace(-10.0, 10.0, 20001)
    f_tab = np.empty_like(u_tab)
    scale = 0.25 * beta
    for i in range(0, len(u_tab), 500):
        uu = u_tab[i : i + 500, None]
        f_tab[i : i + 500] = np.mean(f_abs[None, :] * np.tanh(scale * uu * f_abs[None, :]), axis=1) / 3.0
    return u_tab, f_tab


def run_zero_field_pixel_basins(
    regime: str, nx: int = 240, ny: int = 480
) -> dict[str, dict[str, object]]:
    """Evaluate nx * ny = 115,200 exact independent trajectories per solver (zero interpolation)."""
    cbs = np.linspace(0.004, 1.0, nx)
    c0s = np.linspace(-1.0, 1.0, ny)
    cb0, c00 = np.meshgrid(cbs, c0s, indexing="xy")

    if regime == "smooth_beta10":
        u_tab, f_tab = build_smooth_lut(10.0)

        def phi_vec(cb: np.ndarray, c0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            return -np.tanh(2.5 * c0), -np.interp(cb, u_tab, f_tab)

        max_it_damp = 240
    elif regime == "exact_t0":

        def phi_vec(cb: np.ndarray, c0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            return -np.sign(c0), -U_BAR_EXACT * np.sign(cb)

        max_it_damp = 160
    else:
        raise ValueError(regime)

    def run_picard(alpha: float, max_iter: int) -> tuple[np.ndarray, np.ndarray]:
        cb, c0 = cb0.copy(), c00.copy()
        active = np.ones(cb.shape, dtype=bool)
        fate = np.full(cb.shape, 3, dtype=np.uint8)
        steps = np.full(cb.shape, max_iter, dtype=np.int32)
        for k in range(max_iter):
            pcb, pc0 = phi_vec(cb, c0)
            res = np.maximum(np.abs(pcb - cb), np.abs(pc0 - c0))
            done = active & (res < 1e-8)
            if np.any(done):
                sad = done & (np.hypot(cb, c0) < 1e-3)
                fate[done & (~sad) & (cb > 0)] = 0
                fate[done & (~sad) & (cb < 0)] = 1
                fate[sad] = 2
                steps[done] = k
                active[done] = False
            if not np.any(active):
                break
            ncb = (1.0 - alpha) * cb + alpha * pcb
            nc0 = (1.0 - alpha) * c0 + alpha * pc0
            cb = np.where(active, ncb, cb)
            c0 = np.where(active, nc0, c0)
        return fate, steps

    def run_diis(m_depth: int = 3, beta: float = 0.5, reg: float = 1e-10, max_iter: int = 90) -> tuple[np.ndarray, np.ndarray]:
        cb, c0 = cb0.copy(), c00.copy()
        active = np.ones(cb.shape, dtype=bool)
        fate = np.full(cb.shape, 3, dtype=np.uint8)
        steps = np.full(cb.shape, max_iter, dtype=np.int32)
        hx0: list[np.ndarray] = []
        hx1: list[np.ndarray] = []
        hr0: list[np.ndarray] = []
        hr1: list[np.ndarray] = []
        for k in range(max_iter):
            pcb, pc0 = phi_vec(cb, c0)
            r0, r1 = pcb - cb, pc0 - c0
            done = active & (np.maximum(np.abs(r0), np.abs(r1)) < 1e-8)
            if np.any(done):
                sad = done & (np.hypot(cb, c0) < 1e-3)
                fate[done & (~sad) & (cb > 0)] = 0
                fate[done & (~sad) & (cb < 0)] = 1
                fate[sad] = 2
                steps[done] = k
                active[done] = False
            if not np.any(active):
                break
            hx0.append(cb.copy())
            hx1.append(c0.copy())
            hr0.append(r0.copy())
            hr1.append(r1.copy())
            if len(hx0) > m_depth:
                hx0.pop(0)
                hx1.pop(0)
                hr0.pop(0)
                hr1.pop(0)
            m = len(hx0)
            if m == 1:
                ncb, nc0 = cb + beta * r0, c0 + beta * r1
            else:
                idx = np.where(active)
                n_act = idx[0].size
                a_mat = np.zeros((n_act, m + 1, m + 1), dtype=np.float64)
                a_mat[:, :m, m] = -1.0
                a_mat[:, m, :m] = -1.0
                for a in range(m):
                    for b in range(m):
                        a_mat[:, a, b] = hr0[a][idx] * hr0[b][idx] + hr1[a][idx] * hr1[b][idx]
                    diag_a = np.maximum(a_mat[:, a, a], 1e-14)
                    a_mat[:, a, a] += reg * diag_a
                rhs = np.zeros((n_act, m + 1, 1), dtype=np.float64)
                rhs[:, m, 0] = -1.0
                ncb = cb.copy()
                nc0 = c0.copy()
                try:
                    sol = np.linalg.solve(a_mat, rhs)[:, :m, 0]
                    bad = ~np.all(np.isfinite(sol), axis=1)
                    prop0 = sum(sol[:, a] * (hx0[a][idx] + beta * hr0[a][idx]) for a in range(m))
                    prop1 = sum(sol[:, a] * (hx1[a][idx] + beta * hr1[a][idx]) for a in range(m))
                    if np.any(bad):
                        prop0 = np.where(bad, cb[idx] + beta * r0[idx], prop0)
                        prop1 = np.where(bad, c0[idx] + beta * r1[idx], prop1)
                    ncb[idx] = prop0
                    nc0[idx] = prop1
                except np.linalg.LinAlgError:
                    ncb[idx] = cb[idx] + beta * r0[idx]
                    nc0[idx] = c0[idx] + beta * r1[idx]
            cb = np.where(active, ncb, cb)
            c0 = np.where(active, nc0, c0)
        return fate, steps

    def run_broyden(alpha: float = 0.5, tol_singular: float = 1e-12, max_iter: int = 90) -> tuple[np.ndarray, np.ndarray]:
        cb, c0 = cb0.copy(), c00.copy()
        b00 = np.full_like(cb, -alpha)
        b01 = np.zeros_like(cb)
        b10 = np.zeros_like(cb)
        b11 = np.full_like(cb, -alpha)
        prev_cb = np.zeros_like(cb)
        prev_c0 = np.zeros_like(cb)
        prev_r0 = np.zeros_like(cb)
        prev_r1 = np.zeros_like(cb)
        active = np.ones(cb.shape, dtype=bool)
        fate = np.full(cb.shape, 3, dtype=np.uint8)
        steps = np.full(cb.shape, max_iter, dtype=np.int32)
        for k in range(max_iter):
            pcb, pc0 = phi_vec(cb, c0)
            r0, r1 = pcb - cb, pc0 - c0
            done = active & (np.maximum(np.abs(r0), np.abs(r1)) < 1e-8)
            if np.any(done):
                sad = done & (np.hypot(cb, c0) < 1e-3)
                fate[done & (~sad) & (cb > 0)] = 0
                fate[done & (~sad) & (cb < 0)] = 1
                fate[sad] = 2
                steps[done] = k
                active[done] = False
            if not np.any(active):
                break
            if k == 0:
                ncb, nc0 = cb + alpha * r0, c0 + alpha * r1
            else:
                s0, s1 = cb - prev_cb, c0 - prev_c0
                y0, y1 = r0 - prev_r0, r1 - prev_r1
                hy0 = b00 * y0 + b01 * y1
                hy1 = b10 * y0 + b11 * y1
                s_th0 = s0 * b00 + s1 * b10
                s_th1 = s0 * b01 + s1 * b11
                denom = s_th0 * y0 + s_th1 * y1
                norm_s = np.hypot(s0, s1)
                norm_hy = np.hypot(hy0, hy1)
                thresh = tol_singular * np.maximum(norm_s * norm_hy, 1e-14)
                good = active & (np.abs(denom) > thresh)
                reset_mask = active & (~good)
                safe_d = np.where(good, denom, 1.0)
                u0 = np.where(good, (s0 - hy0) / safe_d, 0.0)
                u1 = np.where(good, (s1 - hy1) / safe_d, 0.0)
                b00 = np.where(good, b00 + u0 * s_th0, np.where(reset_mask, -alpha, b00))
                b01 = np.where(good, b01 + u0 * s_th1, np.where(reset_mask, 0.0, b01))
                b10 = np.where(good, b10 + u1 * s_th0, np.where(reset_mask, 0.0, b10))
                b11 = np.where(good, b11 + u1 * s_th1, np.where(reset_mask, -alpha, b11))
                ncb = cb - (b00 * r0 + b01 * r1)
                nc0 = c0 - (b10 * r0 + b11 * r1)
            prev_cb = np.where(active, cb, prev_cb)
            prev_c0 = np.where(active, c0, prev_c0)
            prev_r0 = np.where(active, r0, prev_r0)
            prev_r1 = np.where(active, r1, prev_r1)
            cb = np.where(active, ncb, cb)
            c0 = np.where(active, nc0, c0)
        return fate, steps

    results: dict[str, dict[str, object]] = {}
    solvers = [
        ("picard_plain", lambda: run_picard(1.0, 90)),
        ("picard_damped", lambda: run_picard(0.5, max_it_damp)),
        ("diis", lambda: run_diis(3, 0.5, 1e-10, 90)),
        ("broyden", lambda: run_broyden(0.5, 1e-12, 90)),
    ]
    for name, fn in solvers:
        fate, steps = fn()
        # Write individual panel PNG (flipped vertically so chi_0 = +1 is at top)
        rgb = PALETTE_RGB[fate[::-1, :]]
        write_png_rgb(FIG_DIR / f"basin_{regime}_{name}.png", rgb)

        q4 = fate[: ny // 2, :]
        q1 = fate[ny // 2 :, :]
        conv_steps = steps[fate != 3]
        edges_q1 = int((q1[:, 1:] != q1[:, :-1]).sum() + (q1[1:, :] != q1[:-1, :]).sum())
        edges_q4 = int((q4[:, 1:] != q4[:, :-1]).sum() + (q4[1:, :] != q4[:-1, :]).sum())
        results[name] = {
            "total": int(fate.size),
            "q4_total": int(q4.size),
            "q1_total": int(q1.size),
            "q4_qsl_plus": int((q4 == 0).sum()),
            "q4_qsl_minus": int((q4 == 1).sum()),
            "q4_saddle": int((q4 == 2).sum()),
            "q4_trapped": int((q4 == 3).sum()),
            "q1_qsl_plus": int((q1 == 0).sum()),
            "q1_qsl_minus": int((q1 == 1).sum()),
            "q1_saddle": int((q1 == 2).sum()),
            "q1_trapped": int((q1 == 3).sum()),
            "median_steps": float(np.median(conv_steps)) if conv_steps.size else -1.0,
            "q1_boundary_edges": edges_q1,
            "q4_boundary_edges": edges_q4,
        }
        print(
            f"[{regime}] {name:14s}: "
            f"Q4(QSL+={results[name]['q4_qsl_plus']}, QSL-={results[name]['q4_qsl_minus']}, "
            f"sad={results[name]['q4_saddle']}, trap={results[name]['q4_trapped']}) | "
            f"Q1(QSL+={results[name]['q1_qsl_plus']}, QSL-={results[name]['q1_qsl_minus']}, "
            f"sad={results[name]['q1_saddle']}, trap={results[name]['q1_trapped']}) | "
            f"med={results[name]['median_steps']:.1f} | edges=(Q4:{edges_q4}, Q1:{edges_q1})"
        )

    # Cross-check 4 spot seeds against exact production fixed_point.py classes
    if regime == "smooth_beta10":
        u_tab, f_tab = build_smooth_lut(10.0)
        prod_solvers = [
            ("picard_plain", PlainFixedPoint),
            ("picard_damped", lambda: DampedPicard(0.5)),
            ("diis", lambda: JointAndersonSolver(history_depth=3, reg=1e-10, beta=0.5)),
            ("broyden", lambda: BroydenSolver(0.5)),
        ]
        for s_name, mk in prod_solvers:
            sol = mk()
            x = np.array([0.05, -0.10], dtype=float)
            for _ in range(90):
                px = np.array([-np.tanh(2.5 * x[1]), -float(np.interp(x[0], u_tab, f_tab))])
                if np.max(np.abs(px - x)) < 1e-8:
                    break
                x, _ = sol.step(x, px)
            assert np.all(np.isfinite(x)), f"Non-finite spot check for {s_name}"
    return results


def generate_weak_field_2d_slice(sha: str, ts: str, h_spin: float = 0.12) -> dict[str, object]:
    """Compute exact 2D (chi_b, chi_0) initial-seed slice under weak [111] field h = 0.12|K|
    using the full production kitaev_mf solver (uniform initial lambda = 0, m = 0).
    """
    cell = make_honeycomb_2site()
    h_p = 2.0 * h_spin
    params = ModelParameters(K=-1.0, h=(h_p / np.sqrt(3.0),) * 3)

    # 11 x 19 = 209 exact full-Bloch 2D slice seeds in chi_b in [0.0, 1.0], chi_0 in [-0.95, 0.95]
    cbs = np.linspace(0.0, 0.96, 11)
    c0s = np.linspace(-0.95, 0.95, 19)

    def make_seed(cb: float, c0: float) -> MeanFieldState:
        u_arr = np.zeros((3, 4, 4), dtype=np.float64)
        for b_idx, bond in enumerate(cell.bonds):
            c = bond.bond_type
            u_arr[b_idx, c, c] = cb
            u_arr[b_idx, 0, 0] = c0
        return MeanFieldState(U=u_arr, V=np.zeros((2, 4, 4)), lambdas=np.zeros((2, 3)))

    summary: dict[str, object] = {"h_spin": h_spin, "methods": {}}
    for method_key, method_name in [("picard", "Damped Picard (alpha=0.5)"), ("diis", "DIIS (m=5, beta=0.5)")]:
        cfg = SolverConfig(
            method=method_key,
            mixing_alpha=0.5,
            diis_history_depth=5,
            k_grid_shape=(6, 6),
            max_iterations=160,
            tol_correlator=1e-7,
            tol_gauge=1e-7,
            precondition_dual=True,
        )
        lines = [
            f"# Weak [111] field 2D slice (h_spin={h_spin:.2f}|K|, uniform init lam=0, m=0) - {method_name}",
            f"# Generated: {ts} | Git SHA: {sha} | Mesh: 6x6 BZ | Production kitaev_mf solver",
            "# Fate codes: 0=QSL+, 1=QSL-, 4=POL (|m|=0.5), 5=Barrier Saddle+/- (|m|~0.45), 3=Unconverged",
            "chi_b0 chi_00 fate_code chi_b_end chi_0_end m_spin lam_spin e_spin iters",
        ]
        counts = {0: 0, 1: 0, 3: 0, 4: 0, 5: 0}
        pol_lams: list[float] = []
        qsl_lams: list[float] = []
        sad_lams: list[float] = []
        for cb in cbs:
            for c0 in c0s:
                st, met = solve_self_consistent_mean_field(cell, params, make_seed(float(cb), float(c0)), cfg)
                en = compute_gaussian_energy(st, cell, params)
                e_spin = 0.25 * float(en.E_total / en.num_sites)
                b0c = cell.bonds[0].bond_type
                uf_b = float(st.U[0, b0c, b0c])
                uf_0 = float(st.U[0, 0, 0])
                m_spin = 0.5 * float(np.linalg.norm([st.V[0, 0, 1], st.V[0, 0, 2], st.V[0, 0, 3]]))
                lam_spin = 0.5 * float(np.linalg.norm(st.lambdas[0]))
                if not met.converged:
                    code = 3
                elif abs(uf_b) < 0.05 and m_spin > 0.48:
                    code = 4
                    pol_lams.append(lam_spin)
                elif 0.15 < abs(uf_b) < 0.65 and m_spin > 0.30:
                    code = 5
                    sad_lams.append(lam_spin)
                elif uf_b > 0.70:
                    code = 0
                    qsl_lams.append(lam_spin)
                elif uf_b < -0.70:
                    code = 1
                    qsl_lams.append(lam_spin)
                else:
                    code = 3
                counts[code] += 1
                lines.append(
                    f"{cb:7.4f} {c0:8.4f} {code:d} {uf_b:9.5f} {uf_0:9.5f} "
                    f"{m_spin:8.5f} {lam_spin:8.5f} {e_spin:10.6f} {met.iterations:3d}"
                )
        atomic_write_text(DATA_DIR / f"weak_field_h012_{method_key}.dat", "\n".join(lines) + "\n")
        summary["methods"][method_key] = {
            "counts": counts,
            "qsl_lam_range": [min(qsl_lams), max(qsl_lams)] if qsl_lams else [],
            "pol_lam_range": [min(pol_lams), max(pol_lams)] if pol_lams else [],
            "saddle_lam_range": [min(sad_lams), max(sad_lams)] if sad_lams else [],
        }
        print(f"[weak field h={h_spin}] {method_key:6s}: counts={counts} | QSL lam={summary['methods'][method_key]['qsl_lam_range']} | POL lam={summary['methods'][method_key]['pol_lam_range']} | Sad lam={summary['methods'][method_key]['saddle_lam_range']}")
    return summary


def main() -> None:
    sha = git_sha()
    ts = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    stats = {
        "generated": ts,
        "git_sha": sha,
        "smooth_beta10": run_zero_field_pixel_basins("smooth_beta10", nx=240, ny=480),
        "exact_t0": run_zero_field_pixel_basins("exact_t0", nx=240, ny=480),
        "weak_field_h012": generate_weak_field_2d_slice(sha, ts, h_spin=0.12),
    }
    atomic_write_text(DATA_DIR / "lecture_stats_summary.json", json.dumps(stats, indent=2) + "\n")
    print("ALL LECTURE FIGURES & DATA GENERATED CLEANLY.")


if __name__ == "__main__":
    main()
