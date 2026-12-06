"""Unit tests for Track F3B-02 (HC-04): multi-cell phase diagrams, Klein duality, and ED/PAV/VAP.

Deterministic non-LLM oracles verifying:
1. 6-site sqrt(3)xsqrt(3) geometry and exact folding parity (<= 1e-12) across 2-, 4-, 6-, 8-, and 18-site cells.
2. Exact 4-sublattice Klein duality (<= 1e-12) across rectangular_4site, 2x2 supercell, and N=8 exact ED,
   plus explicit separation of w=0 ghost dimers (det U_b = -1) from physical singlet VBS dimers (w=0.5).
3. Exact spin-ED oracle parity (<= 1e-11) vs kitaev-numerics N=8, 12 exports and independent Kronecker ED.
4. Positive-weight (w > 1e-14) Gutzwiller PAV/VAP variational sandwich (E_ED <= E_VAP <= E_PAV) and
   projection-reversal detection across Cut A, Slice B1, Slice B2, and Slice B3.
5. HC-04.yaml contract integrity and ACID benchmark SHA-256 / conventions-v3.0 provenance.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import yaml
from numpy.typing import NDArray

from kitaev_mf.domain.constants import M_MATRICES
from kitaev_mf.domain.lattice import (
    DEFAULT_D_NN,
    make_honeycomb_2site,
    make_honeycomb_4site_rectangular,
    make_honeycomb_6site_sqrt3,
    make_honeycomb_supercell,
)
from kitaev_mf.domain.parameters import ModelParameters
from kitaev_mf.domain.solver import SolverConfig
from kitaev_mf.domain.state import MeanFieldState
from kitaev_mf.services.multicell_phase_diagram import (
    classify_multicell_order,
    make_multicell_seed_suite,
    solve_multicell_competition,
    verify_multicell_folding_parity,
)
from kitaev_mf.services.phase_stability import verify_klein_duality_invariance
from kitaev_mf.services.solver import solve_self_consistent_mean_field
from test.oracles.cluster_ed_oracle import (
    PeriodicSpinCluster,
    classify_cluster_covariance_order,
    make_sqrt3_6site_spin_cluster,
    make_torus_spin_cluster,
    solve_cluster_exact_ed,
)
from test.oracles.cluster_projection_audit import (
    _make_cluster_seed,
    audit_cluster_projection_competition,
    project_bloch_state_onto_cluster,
)

REPO_ROOT = Path(__file__).resolve().parents[2]


def _independent_kronecker_ed(cluster: PeriodicSpinCluster, params: ModelParameters) -> float:
    """Independent standard-Pauli sparse Kronecker-product exact diagonalization oracle."""
    from scipy import sparse

    n = cluster.n_sites
    i2 = sparse.eye(2, dtype=np.complex128, format="csr")
    paulis = (
        sparse.csr_matrix(np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)),
        sparse.csr_matrix(np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)),
        sparse.csr_matrix(np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)),
    )

    def _site_op(s: int, comp: int) -> sparse.csr_matrix:
        mat = sparse.csr_matrix(np.array([[1.0 + 0.0j]], dtype=np.complex128))
        for k in range(n):
            mat = sparse.kron(mat, paulis[comp] if k == s else i2, format="csr")
        return mat

    ops = [[_site_op(s, c) for c in range(3)] for s in range(n)]
    h_sp = sparse.csr_matrix((1 << n, 1 << n), dtype=np.complex128)
    for b in cluster.bonds:
        jm = params.exchange_matrix(b.bond_type)
        for a in range(3):
            for c in range(3):
                if jm[a, c] != 0.0:
                    h_sp = h_sp + float(jm[a, c]) * (ops[b.site_i][a] @ ops[b.site_j][c])
    for s in range(n):
        for a in range(3):
            if params.h_vec[a] != 0.0:
                h_sp = h_sp - float(params.h_vec[a]) * ops[s][a]
    h_dense: NDArray[np.complex128] = np.asarray(h_sp.toarray(), dtype=np.complex128)
    return float(np.linalg.eigvalsh(0.5 * (h_dense + h_dense.conj().T))[0] / float(n))


def test_sqrt3_6site_geometry_and_multicell_folding_parity() -> None:
    """Verify 6-site sqrt(3)xsqrt(3) cell geometry and <= 1e-12 folding parity across all cells."""
    cell2 = make_honeycomb_2site()
    cell6 = make_honeycomb_6site_sqrt3()

    assert cell6.num_sublattices == 6
    assert len(cell6.bonds) == 9
    assert len(cell6.plaquettes) == 3
    assert [b.bond_type for b in cell6.bonds].count(1) == 3
    assert [b.bond_type for b in cell6.bonds].count(2) == 3
    assert [b.bond_type for b in cell6.bonds].count(3) == 3

    area2 = abs(float(cell2.a1[0] * cell2.a2[1] - cell2.a1[1] * cell2.a2[0]))
    area6 = abs(float(cell6.a1[0] * cell6.a2[1] - cell6.a1[1] * cell6.a2[0]))
    assert np.isclose(area6, 3.0 * area2, atol=1e-14)
    assert np.isclose(float(np.linalg.norm(cell6.a1)), math.sqrt(3.0), atol=1e-14)
    assert np.isclose(float(np.linalg.norm(cell6.a2)), math.sqrt(3.0), atol=1e-14)

    for b in cell6.bonds:
        assert np.isclose(float(np.linalg.norm(cell6.bond_vector(b))), DEFAULT_D_NN, atol=1e-14)
    for plaq in cell6.plaquettes:
        loop_sum = np.zeros(2, dtype=np.float64)
        for b_idx, ori in plaq.oriented_bonds:
            loop_sum += float(ori) * cell6.bond_vector(cell6.bonds[b_idx])
        assert float(np.linalg.norm(loop_sum)) < 1e-14

    b1, b2 = cell6.reciprocal_vectors
    assert np.isclose(float(np.dot(cell6.a1, b1)), 2.0 * math.pi, atol=1e-14)
    assert np.isclose(float(np.dot(cell6.a2, b2)), 2.0 * math.pi, atol=1e-14)
    assert abs(float(np.dot(cell6.a1, b2))) < 1e-14
    assert abs(float(np.dot(cell6.a2, b1))) < 1e-14

    # Exact folding parity across all four enlarged honeycomb cells
    st2 = MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52)
    params = ModelParameters(K=-1.0, Gamma=0.25, Gamma_prime=-0.10, h=(0.05, 0.04, 0.03))
    for target in (
        make_honeycomb_4site_rectangular(),
        make_honeycomb_supercell(2, 2),
        cell6,
        make_honeycomb_supercell(3, 3),
    ):
        e_diff, spec_diff = verify_multicell_folding_parity(
            st2, target, params, k_grid_shape=(3, 3)
        )
        assert e_diff <= 1e-12
        assert spec_diff <= 1e-12


def test_cut_a_klein_duality_and_zero_weight_ghost_dimer_detection() -> None:
    """Verify <= 1e-12 Klein duality on Cut A and explicit separation of w=0 ghost vs w=0.5 VBS."""
    cell4 = make_honeycomb_4site_rectangular()
    cell8 = make_honeycomb_supercell(2, 2)
    cl8 = make_torus_spin_cluster(2, 2)
    cfg4 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=110,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )

    # 1. FM Heisenberg (phi=180 deg) -> spontaneous w=0 ghost dimer flagged & filtered; Klein dual is Stripy
    p_fm = ModelParameters(K=0.0, J=-1.0)
    res_fm = solve_multicell_competition(cell4, p_fm, cfg4)
    assert res_fm.had_zero_weight_dimer_artifact is True
    assert any(
        b.order_label == "dimer_ghost_w0" and b.is_dimer_zero_weight for b in res_fm.branches
    )
    assert res_fm.status == "ok"
    assert res_fm.physical_unprojected_winner is not None
    assert res_fm.physical_unprojected_winner.order_label == "fm"
    assert np.isclose(res_fm.physical_unprojected_winner.energy_per_site, -1.5, atol=1e-12)

    # On rectangular_4site, O_Z-block-diagonal fm_z obeys exact Klein duality (<= 1e-12);
    # on supercell_8site_2x2, arbitrary orientations (incl. [111] FM) obey exact Klein duality.
    fm_z_branch = [b for b in res_fm.branches if b.seed_name == "fm_z"][0]
    ver_fm = verify_klein_duality_invariance(
        cell4, 0.0, -1.0, fm_z_branch.state, k_grid_shape=(6, 6)
    )
    assert ver_fm.oz_mixing_norm <= 1e-12
    assert ver_fm.energy_diff <= 1e-12
    assert ver_fm.max_spectral_diff <= 1e-12
    assert ver_fm.order_dual == "stripy"

    res_fm8 = solve_multicell_competition(
        cell8,
        p_fm,
        SolverConfig(
            k_grid_shape=(4, 4),
            max_iterations=80,
            tol_correlator=1e-10,
            tol_gauge=1e-10,
            method="diis",
            mixing_alpha=0.5,
        ),
    )
    assert res_fm8.physical_unprojected_winner is not None
    ver_fm8 = verify_klein_duality_invariance(
        cell8, 0.0, -1.0, res_fm8.physical_unprojected_winner.state, k_grid_shape=(4, 4)
    )
    assert ver_fm8.energy_diff <= 1e-12
    assert ver_fm8.max_spectral_diff <= 1e-12

    # 2. AFM Heisenberg (phi=0 deg) -> physical singlet VBS dimer has w_dimer = 0.5 > 0
    p_afm = ModelParameters(K=0.0, J=+1.0)
    res_afm = solve_multicell_competition(cell4, p_afm, cfg4)
    assert res_afm.had_zero_weight_dimer_artifact is False
    vbs_branches = [b for b in res_afm.branches if b.order_label == "dimer_vbs_physical"]
    assert len(vbs_branches) >= 1
    assert vbs_branches[0].dimer_physical_weight is not None
    assert np.isclose(vbs_branches[0].dimer_physical_weight, 0.5, atol=1e-12)

    # 3. Exact N=8 periodic ED and 2x2 scMFT Klein duality at generic Cut A points
    for deg in (30.0, 150.0, 296.56505118):
        phi = math.radians(deg)
        j_v, k_v = math.cos(phi), math.sin(phi)
        ed_orig = solve_cluster_exact_ed(cl8, ModelParameters(K=k_v, J=j_v)).e_ed_per_site
        ed_dual = solve_cluster_exact_ed(
            cl8, ModelParameters(K=k_v + 2.0 * j_v, J=-j_v)
        ).e_ed_per_site
        assert abs(ed_orig - ed_dual) <= 1e-12
        st_q = MeanFieldState.from_pure_kitaev(cell8, 1.0, -0.52)
        ver8 = verify_klein_duality_invariance(cell8, k_v, j_v, st_q, k_grid_shape=(4, 4))
        assert ver8.energy_diff <= 1e-12
        assert ver8.max_spectral_diff <= 1e-12


def test_exact_spin_ed_oracle_matches_kitaev_numerics_and_kronecker() -> None:
    """Verify cluster spin-ED matches kitaev-numerics N=8,12 exports and independent Kronecker ED."""
    ed_file = REPO_ROOT / "data/external/kitaev_numerics/ed_torus_field_sweep_n8_n12_n18.dat"
    ref_map: dict[tuple[int, float], float] = {}
    for ln in ed_file.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s or s.startswith("#") or s.startswith("N_sites"):
            continue
        parts = s.split()
        ref_map[(int(parts[0]), round(float(parts[4]), 6))] = float(parts[5])

    for nx, ny in ((2, 2), (2, 3)):
        cl = make_torus_spin_cluster(nx, ny)
        for h_mag in (0.0, 0.25):
            comp = h_mag / math.sqrt(3.0)
            p = ModelParameters(K=-1.0, h=(comp, comp, comp))
            ed = solve_cluster_exact_ed(cl, p)
            assert abs(ed.e_ed_per_site - ref_map[(cl.n_sites, round(h_mag, 6))]) <= 1e-11

    # General off-diagonal K-J-Gamma-Gamma'-h parity against independent Kronecker ED
    p_gen = ModelParameters(K=-1.0, J=0.12, Gamma=0.45, Gamma_prime=-0.10, h=(0.15, -0.08, 0.22))
    for cl in (make_sqrt3_6site_spin_cluster(), make_torus_spin_cluster(2, 2)):
        e_fast = solve_cluster_exact_ed(cl, p_gen).e_ed_per_site
        e_kron = _independent_kronecker_ed(cl, p_gen)
        assert abs(e_fast - e_kron) <= 1e-12


def test_positive_weight_projection_sandwich_and_reversals() -> None:
    """Verify E_ED <= E_VAP <= E_PAV, w > 1e-14, enlarged-cell gain, and projection reversals."""
    cl6 = make_sqrt3_6site_spin_cluster()
    cl8 = make_torus_spin_cluster(2, 2)
    cell2 = make_honeycomb_2site()
    cfg2 = SolverConfig(
        k_grid_shape=(10, 10),
        max_iterations=100,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
    )

    # 1. Cut A hidden-SU(2) Stripy point: 4-site Stripy matches exact ED and beats projected 2-site QSL
    p_st = ModelParameters(K=-2.0 / math.sqrt(5.0), J=1.0 / math.sqrt(5.0))
    aud_st = audit_cluster_projection_competition(
        cl8, p_st, seed_branches=("qsl_fm", "stripy", "fm_111"), run_vap=True, vap_maxiter=20
    )
    assert aud_st.sandwich_valid is True
    assert aud_st.e_pav_best_per_site is not None
    assert abs(aud_st.e_pav_best_per_site - aud_st.ed.e_ed_per_site) <= 1e-10
    assert aud_st.projected_winner_order == "stripy"

    # 2. Slice B1 K-point softening (K=-1, Gamma=-0.50): 6-site Kekule beats projected 2-site QSL on N=6
    p_b1 = ModelParameters(K=-1.0, Gamma=-0.50)
    st2_b1, _ = solve_self_consistent_mean_field(
        cell2, p_b1, MeanFieldState.from_pure_kitaev(cell2, 1.0, -0.52), cfg2
    )
    e2_proj_b1, w2_b1, _ = project_bloch_state_onto_cluster(cl6, cell2, p_b1, st2_b1)
    assert e2_proj_b1 is not None and w2_b1 > 1e-14
    aud_b1 = audit_cluster_projection_competition(
        cl6, p_b1, seed_branches=("qsl_fm", "fm_111", "kekule_o"), run_vap=True, vap_maxiter=25
    )
    assert aud_b1.sandwich_valid is True
    assert aud_b1.e_pav_best_per_site is not None and aud_b1.e_vap_per_site is not None
    assert aud_b1.e_pav_best_per_site < e2_proj_b1 - 1e-3
    assert aud_b1.ed.e_ed_per_site <= aud_b1.e_vap_per_site <= aud_b1.e_pav_best_per_site + 1e-10

    # 3. Slice B2 leakage-asymmetry projection reversal (K=-1, Gamma=0.55 and 0.65, Gamma'=-0.10) on N=8:
    # at Gamma=0.55 finite KKT relaxes to physical dimer while separate Bloch QSL bound beats Zigzag;
    # at Gamma=0.65 finite KKT converges directly to projected QSL reversal (rev=True).
    p_b2 = ModelParameters(K=-1.0, Gamma=0.55, Gamma_prime=-0.10)
    aud_b2 = audit_cluster_projection_competition(
        cl8, p_b2, seed_branches=("qsl_fm", "zigzag_ac"), run_vap=True, vap_maxiter=20
    )
    assert aud_b2.sandwich_valid is True
    assert aud_b2.e_pav_best_per_site is not None
    assert aud_b2.projected_winner_origin == "finite_cluster_kkt"
    assert aud_b2.projected_winner_order == "dimer_vbs_physical"
    assert aud_b2.bloch_ref_e_pav is not None
    assert aud_b2.ed.e_ed_per_site <= aud_b2.bloch_ref_e_pav < -1.40

    p_b2_65 = ModelParameters(K=-1.0, Gamma=0.65, Gamma_prime=-0.10)
    aud_b2_65 = audit_cluster_projection_competition(
        cl8,
        p_b2_65,
        seed_branches=("qsl_fm", "qsl_afm", "zigzag_ac"),
        run_vap=False,
    )
    assert aud_b2_65.sandwich_valid is True
    assert aud_b2_65.projection_reversal is True
    assert aud_b2_65.projected_winner_origin == "finite_cluster_kkt"
    assert aud_b2_65.projected_winner_order == "qsl"
    assert aud_b2_65.e_pav_best_per_site is not None
    assert aud_b2_65.ed.e_ed_per_site <= aud_b2_65.e_pav_best_per_site < -1.40

    # 4. Slice B3 positive-weight reversal at K=-1, h_[111] = 0.38 on N=8
    comp = 0.38 / math.sqrt(3.0)
    p_b3 = ModelParameters(K=-1.0, h=(comp, comp, comp))
    aud_b3 = audit_cluster_projection_competition(
        cl8, p_b3, seed_branches=("qsl_fm", "fm_kkt"), run_vap=True, vap_maxiter=20
    )
    assert aud_b3.sandwich_valid is True
    assert aud_b3.projection_reversal is True
    assert aud_b3.unprojected_winner_order == "fm"
    assert aud_b3.projected_winner_order == "qsl"


def test_six_site_kekule_ghost_plaquette_and_field_qsl_classification() -> None:
    """Verify decoupled 6-site Kekule-O ghost (w=0) is rejected and [110] QSL stays 'qsl'."""
    cell6 = make_honeycomb_6site_sqrt3()
    cell2 = make_honeycomb_2site()
    cfg6 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=75,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )
    p_gam = ModelParameters(K=-1.0, Gamma=0.60)
    r6 = solve_multicell_competition(cell6, p_gam, cfg6)
    ghosts = [b for b in r6.branches if b.order_label == "plaquette_ghost_w0"]
    qsl6 = [b for b in r6.branches if b.seed_name == "qsl_fm"]
    assert len(ghosts) >= 1 and len(qsl6) == 1
    assert ghosts[0].is_dimer_zero_weight is True
    assert ghosts[0].dimer_physical_weight is not None and ghosts[0].dimer_physical_weight <= 1e-14
    # Without the #27 positive-weight gate, the 6-site ghost beats uniform QSL by ~0.074/site
    assert ghosts[0].energy_per_site < qsl6[0].energy_per_site - 0.05
    assert r6.physical_unprojected_winner is not None
    assert r6.physical_unprojected_winner.order_label != "plaquette_ghost_w0"
    assert r6.physical_unprojected_winner.order_label == "dimer_vbs_physical"
    assert np.isclose(r6.physical_unprojected_winner.energy_per_site, -1.1, atol=1e-10)

    # Field along [110] breaks C3 explicitly without enlarging the unit cell -> stays 'qsl'
    h110 = 0.20 / math.sqrt(2.0)
    p_f = ModelParameters(K=-1.0, Gamma=0.30, Gamma_prime=-0.10, h=(h110, h110, 0.0))
    r2 = solve_multicell_competition(
        cell2,
        p_f,
        SolverConfig(
            k_grid_shape=(10, 10),
            max_iterations=100,
            tol_correlator=1e-10,
            tol_gauge=1e-10,
            method="diis",
            mixing_alpha=0.5,
        ),
    )
    assert r2.physical_unprojected_winner is not None
    assert r2.physical_unprojected_winner.order_label == "qsl"


def test_hc04_contract_and_acid_benchmark_provenance() -> None:
    """Verify locked HC-04.yaml contract schema and Wave-3 ACID .dat/.meta.json integrity."""
    hc_path = REPO_ROOT / "doc/hypotheses/HC-04.yaml"
    assert hc_path.is_file()
    hc = yaml.safe_load(hc_path.read_text(encoding="utf-8"))
    assert hc["id"] == "HC-04"
    assert hc["status"] == "active"
    assert str(hc["version"]) == "1.0"
    assert "2026-12-02" in hc["owner_notes"]
    assert "1e-12" in hc["metrology"]["support_if"]
    assert "1e-14" in hc["metrology"]["support_if"]
    assert "LOG_DISCOVERY_AND_PIVOTS.md" in hc["metrology"]["refute_if"]

    wave3_dir = REPO_ROOT / "data/processed/benchmarks/wave3"
    if not wave3_dir.is_dir():
        return
    meta_files = sorted(wave3_dir.glob("hc04_*.meta.json"))
    for mf in meta_files:
        meta = json.loads(mf.read_text(encoding="utf-8"))
        dat_path = mf.with_suffix("").with_suffix(".dat")
        assert dat_path.is_file(), f"Missing .dat for {mf.name}"
        assert meta["conventions_version"] == "conventions-v3.0"
        assert meta["hypothesis_contract"] == "HC-04"
        assert meta["git_dirty"] is False, f"{mf.name} was exported from a dirty tree!"
        actual_sha = hashlib.sha256(dat_path.read_bytes()).hexdigest()
        assert meta["sha256"] == actual_sha
        lines = [
            ln.strip()
            for ln in dat_path.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.strip().startswith("#")
        ]
        # Header line + data rows
        assert len(lines) - 1 == int(meta["n_rows"])


def test_w5_fail_closed_winners_finite_kkt_p0_kekule_and_120deg_guard() -> None:
    """Verify W5 audit regressions: fail-closed winners, finite KKT residual, p0 Kekule & 120deg."""
    cell4 = make_honeycomb_4site_rectangular()
    cell6 = make_honeycomb_6site_sqrt3()
    cl6 = make_sqrt3_6site_spin_cluster()
    cl8 = make_torus_spin_cluster(2, 2)
    cfg4 = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=110,
        tol_correlator=1e-10,
        tol_gauge=1e-10,
        method="diis",
        mixing_alpha=0.5,
    )

    # 1. Fail closed when only zero-weight ghosts or unconverged records exist (W5 Finding 1)
    p_fm = ModelParameters(K=0.0, J=-1.0)
    suite4 = make_multicell_seed_suite(cell4, p_fm)
    res_ghost_only = solve_multicell_competition(
        cell4, p_fm, cfg4, seeds={"qsl_afm": suite4["qsl_afm"]}
    )
    assert res_ghost_only.status == "only_zero_weight_ghosts"
    assert res_ghost_only.unprojected_winner is None
    assert res_ghost_only.physical_unprojected_winner is None
    assert res_ghost_only.had_zero_weight_dimer_artifact is True
    assert len(res_ghost_only.branches) == 1
    assert res_ghost_only.branches[0].order_label == "dimer_ghost_w0"

    cfg_unconv = SolverConfig(
        k_grid_shape=(6, 6),
        max_iterations=1,
        tol_correlator=1e-12,
        tol_gauge=1e-12,
        method="picard",
        mixing_alpha=0.01,
    )
    res_unconv = solve_multicell_competition(
        cell4, p_fm, cfg_unconv, seeds={"qsl_afm": suite4["qsl_afm"]}
    )
    assert res_unconv.status == "no_kkt_admissible"
    assert res_unconv.unprojected_winner is None
    assert res_unconv.physical_unprojected_winner is None

    # 2. Finite-torus KKT admissibility checks finite covariance residual, not Bloch residual (W5 Finding 2)
    for h_vec in (
        (0.38 / math.sqrt(3.0), 0.38 / math.sqrt(3.0), 0.38 / math.sqrt(3.0)),
        (0.0, 0.0, 0.38),
    ):
        aud_b = audit_cluster_projection_competition(
            cl8,
            ModelParameters(K=-1.0, h=h_vec),
            seed_branches=("fm_kkt",),
            run_vap=False,
        )
        bloch_fm = [b for b in aud_b.branches if b.seed_name == "bloch_2site_qsl_fm"]
        assert len(bloch_fm) == 1
        assert bloch_fm[0].parent_origin == "bloch_2site_projected_bound"
        assert bloch_fm[0].bloch_parent_gauge_residual is not None
        assert bloch_fm[0].bloch_parent_gauge_residual <= 1e-10
        assert bloch_fm[0].max_gauge_residual > 0.05
        assert bloch_fm[0].is_kkt_admissible is False
        assert aud_b.bloch_ref_e_pav is not None
        assert all(
            b.parent_origin == "finite_cluster_kkt" and b.max_gauge_residual <= 1e-10
            for b in aud_b.branches
            if b.is_kkt_admissible
        )

    # Even when a projected 2-site Bloch covariance happens to be gauge-feasible at h=0,
    # it lacks finite-torus KKT stationarity and must stay separate from finite-cluster winners.
    aud_z = audit_cluster_projection_competition(
        cl8,
        ModelParameters(K=-1.0, Gamma=0.30, Gamma_prime=-0.10),
        seed_branches=("qsl_fm", "fm_kkt", "zigzag_ac"),
        run_vap=False,
    )
    bloch_z = [b for b in aud_z.branches if b.seed_name == "bloch_2site_qsl_fm"]
    assert len(bloch_z) == 1
    assert bloch_z[0].max_gauge_residual <= 1e-10
    assert bloch_z[0].is_kkt_admissible is False
    assert aud_z.projected_winner_origin == "finite_cluster_kkt"
    assert aud_z.projected_winner == "qsl_fm"
    assert aud_z.projection_reversal is False
    assert aud_z.bloch_ref_e_pav is not None

    # 3. Finite-cluster Kekule-O uses actual p0 hexagon perimeter: 2 each of x, y, z bonds (W5 Finding 3)
    assert cl6.plaquette0_bond_indices is not None
    p0_set = set(cl6.plaquette0_bond_indices)
    assert len(p0_set) == 6
    p0_types = [cl6.bonds[i].bond_type for i in cl6.plaquette0_bond_indices]
    assert p0_types.count(1) == 2 and p0_types.count(2) == 2 and p0_types.count(3) == 2
    om_kek, _ = _make_cluster_seed(cl6, ModelParameters(K=-1.0, Gamma=-0.5), "kekule_o", (1, 1))
    assert classify_cluster_covariance_order(cl6, om_kek) == "kekule_bond"

    # 4. Tightened 120deg classifier rejects 5+1 outlier and 3D rank-3 antipodal pairs (W5 F5)
    v_51 = np.zeros((6, 4, 4), dtype=np.float64)
    for s in range(5):
        v_51[s] = M_MATRICES[1]
    v_51[5] = -0.5 * M_MATRICES[1] + (math.sqrt(3.0) / 2.0) * M_MATRICES[2]
    st_51 = MeanFieldState(
        U=np.zeros((9, 4, 4), dtype=np.float64),
        V=v_51,
        lambdas=np.zeros((6, 3), dtype=np.float64),
    )
    assert classify_multicell_order(st_51, cell6)[0] == "noncollinear"
    om_51 = np.zeros((24, 24), dtype=np.float64)
    for s in range(6):
        om_51[4 * s : 4 * s + 4, 4 * s : 4 * s + 4] = v_51[s]
    assert classify_cluster_covariance_order(cl6, om_51) == "noncollinear"

    vecs_3d = (
        (1.0, 0.0, 0.0),
        (0.5, math.sqrt(3.0) / 2.0, 0.0),
        (0.5, 1.0 / (2.0 * math.sqrt(3.0)), math.sqrt(2.0 / 3.0)),
    )
    v_3d = np.zeros((6, 4, 4), dtype=np.float64)
    om_3d = np.zeros((24, 24), dtype=np.float64)
    for idx, (vx, vy, vz) in enumerate([*vecs_3d, *[(-x, -y, -z) for x, y, z in vecs_3d]]):
        v_3d[idx] = vx * M_MATRICES[1] + vy * M_MATRICES[2] + vz * M_MATRICES[3]
        om_3d[4 * idx : 4 * idx + 4, 4 * idx : 4 * idx + 4] = v_3d[idx]
    st_3d = MeanFieldState(
        U=np.zeros((9, 4, 4), dtype=np.float64),
        V=v_3d,
        lambdas=np.zeros((6, 3), dtype=np.float64),
    )
    assert classify_multicell_order(st_3d, cell6)[0] == "noncollinear"
    assert classify_cluster_covariance_order(cl6, om_3d) == "noncollinear"

    suite6 = make_multicell_seed_suite(cell6, ModelParameters(K=-1.0))
    assert classify_multicell_order(suite6["120deg_fm"], cell6)[0] == "120deg"
    om_120, _ = _make_cluster_seed(cl6, ModelParameters(K=-1.0), "120deg_fm", (1, 1))
    assert classify_cluster_covariance_order(cl6, om_120) == "120deg"
