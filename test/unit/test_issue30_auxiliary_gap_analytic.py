"""Unit tests for Track F4-04 (`kitaev-mf#30` / `IDEA-001`): closed-form BZ integral & error budget."""

from __future__ import annotations

import hashlib
import json
from math import sqrt
from pathlib import Path

import numpy as np
import pytest

from kitaev_mf.services.auxiliary_gap_analytic import (
    audit_normalization_and_chirality,
    borwein_w3_one,
    build_issue30_error_budget,
    compute_auxiliary_kkt_continuum,
    evaluate_discrete_mesh_analytic,
    extrapolate_discrete_analytic_to_continuum,
    honeycomb_dos_elliptic,
    integrate_against_honeycomb_dos,
    verify_hellmann_feynman_and_susceptibility_fd,
    verify_p_phys_h_lambda_vanishes,
)
from kitaev_mf.services.cubic_gap_perturbation import analyze_cubic_gap_at_point
from kitaev_mf.services.external_chi_anchors import (
    KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA,
    KITAEV_NUMERICS_CHI_EXPORT_SHA256,
    KITAEV_NUMERICS_CHI_GEOMETRY,
    KITAEV_NUMERICS_CHI_SOURCE_REPO,
    KITAEV_NUMERICS_CHI_UNIT_CONVENTION,
    default_external_chi_export_path,
    load_kitaev_numerics_chi_anchors,
)

# 16-digit reference constants independently certified to 35 digits via mpmath AGM quadrature
REF_W3_ONE = 1.5745972375518937
REF_I0_RESOLVENT = 0.5449782599216151
REF_CHI_MF_PAULI = 0.7536203134314784
REF_NORM_LAM_2SITE = 2.2375658014969384
REF_C_MF_CONTINUUM = 10.641799801488216


def test_borwein_w3_and_1d_elliptic_dos_15_digit_accuracy() -> None:
    """Verify Borwein Gamma closed form for `W_3(1)` and 1D elliptic DOS quadrature to <1e-13."""
    w3 = borwein_w3_one()
    assert abs(w3 - REF_W3_ONE) < 1e-14

    norm = integrate_against_honeycomb_dos(lambda x: np.ones_like(x), n_gl=256)
    w3_q = integrate_against_honeycomb_dos(lambda x: x, n_gl=256)
    assert abs(norm - 1.0) < 1e-14
    assert abs(w3_q - w3) < 1e-13

    # Check Dirac-cone linear asymptote rho_hc(x) ~ 2 x / (pi sqrt(3)) as x -> 0+
    x_small = np.array([1e-5, 1e-4], dtype=np.float64)
    rho_small = honeycomb_dos_elliptic(x_small)
    asymp = 2.0 * x_small / (np.pi * sqrt(3.0))
    assert np.allclose(rho_small, asymp, rtol=1e-4)

    cont = compute_auxiliary_kkt_continuum(K=-1.0, n_gl=256)
    assert abs(cont.i0_resolvent - REF_I0_RESOLVENT) < 1e-14
    assert abs(cont.chi_mf_pauli_per_site - REF_CHI_MF_PAULI) < 1e-14
    assert abs(cont.norm_lambda_over_h_2site - REF_NORM_LAM_2SITE) < 1e-14
    assert abs(cont.c_mf_canonical_111 - REF_C_MF_CONTINUUM) < 1e-12

    # Explicitly confirm ||lambda*|| / h != sqrt(5) (differs by +0.0670%)
    assert cont.norm_lambda_over_h_2site > sqrt(5.0) + 1e-3
    assert np.isclose(cont.c_mf_bloch_111, 0.25 * cont.c_mf_canonical_111, atol=1e-15)
    assert np.isclose(cont.c_mf_positive_mass_111, 0.5 * cont.c_mf_canonical_111, atol=1e-15)
    assert np.isclose(
        cont.c_mf_canonical_xyz, 3.0 * sqrt(3.0) * cont.c_mf_canonical_111, atol=1e-13
    )
    assert np.isclose(cont.c_mf_canonical_111_spin_half, 2.0 * cont.c_mf_canonical_111, atol=1e-14)
    assert np.isclose(cont.chi_mf_spin_half_per_site, 0.25 * cont.chi_mf_pauli_per_site, atol=1e-15)


def test_continuum_matches_extrapolated_cubic_gap_perturbation_below_1e10() -> None:
    """Verify `< 1e-10` agreement between 1D elliptic continuum and extrapolated scMFT."""
    cont = compute_auxiliary_kkt_continuum(K=-1.0)
    c_ext, chi_ext, lam_ext = extrapolate_discrete_analytic_to_continuum((49, 73, 97, 145, 193))
    assert abs(c_ext - cont.c_mf_canonical_111) < 1e-10
    assert abs(chi_ext - cont.chi_mf_pauli_per_site) < 1e-10
    assert abs(lam_ext - cont.norm_lambda_over_h_2site) < 1e-10

    # Cross-check against full nonlinear `cubic_gap_perturbation.py` on non-Dirac nk=25, 35
    for nk in (25, 35):
        disc = evaluate_discrete_mesh_analytic(nk, K=-1.0)
        d2, _ = analyze_cubic_gap_at_point(0.002, nk, tol=1e-13)
        d4, _ = analyze_cubic_gap_at_point(0.004, nk, tol=1e-13)
        assert d2.converged and d4.converged
        c_rich = (4.0 * d2.delta_direct_over_h3 - d4.delta_direct_over_h3) / 3.0
        lam_rich = (4.0 * d2.norm_lambda_over_h - d4.norm_lambda_over_h) / 3.0
        assert abs(c_rich - disc.c_mf_canonical_111) < 5e-10
        assert abs(lam_rich - disc.norm_lambda_over_h_2site) < 5e-10
        assert abs(d2.gauge_dimer_gap_can - disc.gauge_dimer_gap_can) < 1e-13


def test_normalization_chirality_zero_hz_and_p_phys_h_lambda_identity() -> None:
    """Verify signed chirality, `[1,1,0]` zero chiral mass, velocity softening & `P H_lam P = 0`."""
    assert verify_p_phys_h_lambda_vanishes((0.7, -1.1, 0.9)) < 1e-15

    aud = audit_normalization_and_chirality(h_mag=0.01, nk=25, tol=1e-13)
    assert aud.p_phys_h_lambda_p_phys_norm < 1e-15
    assert aud.m_signed_pos111_over_h3 > 5.3
    assert np.isclose(aud.m_signed_neg111_over_h3, -aud.m_signed_pos111_over_h3, rtol=1e-10)
    assert np.isclose(aud.m_signed_11m1_over_h3, -aud.m_signed_pos111_over_h3, rtol=1e-10)
    # Leading cubic chiral Dirac mass vanishes identically when h_z = 0!
    assert abs(aud.m_signed_110_over_h3) < 1e-12
    # Fixed-K evaluation on [1,1,0] sees an O(h^2) node shift (must not be confused with Dirac mass!)
    assert aud.fixed_k_110_node_shift_gap > 1e-4
    # Bloch normalization is strictly 1/4 of canonical band separation
    assert np.isclose(
        aud.delta_bloch_pos111_over_h3, 0.25 * aud.delta_can_pos111_over_h3, atol=1e-14
    )
    # Wavefunction renormalization Z = (1 + (r_alpha/E_g)^2 h^2)^(-1) explains S(0) vs exact Delta_can
    cont = compute_auxiliary_kkt_continuum(K=-1.0)
    expected_z_shift = (
        2.0 * abs(aud.m_signed_pos111_over_h3) * ((cont.r_alpha / cont.gauge_dimer_e_g) ** 2) * 1e-4
    )
    assert abs(aud.band_sep_vs_two_mass_diff - expected_z_shift) < 5e-5
    # Negative quadratic Dirac velocity softening toward spinodal
    assert aud.velocity_renorm_coeff_h2 < -3.0


def test_hellmann_feynman_and_susceptibility_fd_match_analytic() -> None:
    """Verify `e(h) - e(0) = -1/2 chi h^2` and `m(h) = chi h` match exact discrete `chi_MF`."""
    hf = verify_hellmann_feynman_and_susceptibility_fd(h_grid=(0.002, 0.004, 0.008), nk=25)
    # Rule 02 sec. 2 conditioning: Richardson (4*chi_e[0.002] - chi_e[0.004])/3 amplifies
    # IEEE-754 double-precision ULP diffs in e(h)-e(0) by (4/3)*(2/0.002^2) ~ 6.67e5 (~1.5e-10 floor).
    assert hf.energy_vs_analytic_diff < 1e-9
    assert hf.mag_vs_analytic_diff < 1e-9


def test_issue30_error_budget_and_x05_contract_slot() -> None:
    """Verify complete `#30` side-by-side error budget against `kitaev-numerics#31` and `X-05`."""
    budget = build_issue30_error_budget()
    assert len(budget.susceptibility_rows) == 3
    assert budget.chi_source_sha256 == KITAEV_NUMERICS_CHI_EXPORT_SHA256
    assert budget.chi_source_mode == "canonical_export"
    assert budget.chi_source_path == str(default_external_chi_export_path())
    row18 = next(r for r in budget.susceptibility_rows if r.n_sites == 18)
    assert np.isclose(row18.ed_chi_iso_pauli, 3.343038701081, atol=1e-11)
    assert np.isclose(row18.ratio_ed_iso_over_mf, 3.343038701081 / REF_CHI_MF_PAULI, rtol=1e-10)
    assert row18.ratio_ed_iso_over_mf > 4.4  # Auxiliary KKT underestimates ED chi by ~4.44x!

    # Scalar proxy t15 is ~5.39x larger than auxiliary KKT, and X-05 remains cleanly blocked
    assert np.isclose(budget.t15_scalar_proxy_111, 4.0 / (0.2641**2), rtol=1e-12)
    assert 5.3 < budget.t15_over_mf_ratio < 5.5
    assert budget.x05_physical_slot.contract_id == "X-05"
    assert budget.x05_physical_slot.status == "blocked_on_upstream_kitaev_walk_geometry_16"
    assert budget.x05_physical_slot.c_phys_canonical_111 is None


def test_issue42_chi_loader_provenance_and_tamper_controls(tmp_path: Path) -> None:
    """Verify #42 & W5 F1 controls: fail-closed bytes, missing/mismatched sidecar & metadata."""
    # 1. Default verified external export mode (dat_path=None -> data/external/kitaev_numerics/*.dat)
    can_default_rows = load_kitaev_numerics_chi_anchors(None)
    assert len(can_default_rows) == 3
    assert all(
        r.source_mode == "canonical_export"
        and r.source_sha256 == KITAEV_NUMERICS_CHI_EXPORT_SHA256
        and r.source_repo == KITAEV_NUMERICS_CHI_SOURCE_REPO
        and r.source_git_sha == KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA
        for r in can_default_rows
    )

    # 2. Explicit nonexistent path must fail closed
    missing = tmp_path / "does_not_exist.dat"
    with pytest.raises(FileNotFoundError, match="not found"):
        load_kitaev_numerics_chi_anchors(missing)
    with pytest.raises(FileNotFoundError, match="not found"):
        build_issue30_error_budget(chi_dat_path=missing)

    # 3. Copy real canonical export bytes; missing sidecar fails closed in pinned canonical mode
    can_bytes = default_external_chi_export_path().read_bytes()
    bare_can = tmp_path / "canonical_no_meta.dat"
    bare_can.write_bytes(can_bytes)
    with pytest.raises(FileNotFoundError, match="sidecar"):
        load_kitaev_numerics_chi_anchors(bare_can)
    with pytest.raises(FileNotFoundError, match="sidecar"):
        build_issue30_error_budget(chi_dat_path=bare_can)

    # Disabling metadata verification cannot bypass pinned canonical hash mode
    with pytest.raises(ValueError, match="verify_meta=False"):
        load_kitaev_numerics_chi_anchors(bare_can, verify_meta=False)
    with pytest.raises(ValueError, match="verify_meta=False"):
        build_issue30_error_budget(chi_dat_path=bare_can, verify_chi_meta=False)

    # Disabling both requires custom_file mode (never canonical_export without verified metadata)
    unver_rows = load_kitaev_numerics_chi_anchors(
        bare_can, require_canonical_hash=False, verify_meta=False
    )
    assert all(r.source_mode == "custom_file" for r in unver_rows)
    unver_budget = build_issue30_error_budget(
        chi_dat_path=bare_can, require_canonical_chi_hash=False, verify_chi_meta=False
    )
    assert unver_budget.chi_source_mode == "custom_file"

    # Contradictory metadata fields (e.g. wrong repo / git_sha / unit_convention) fail closed even with canonical SHA
    good_meta = {
        "source_repo": KITAEV_NUMERICS_CHI_SOURCE_REPO,
        "git_sha": KITAEV_NUMERICS_CHI_EXPORT_GIT_SHA,
        "sha256": KITAEV_NUMERICS_CHI_EXPORT_SHA256,
        "unit_convention": KITAEV_NUMERICS_CHI_UNIT_CONVENTION,
        "geometry": KITAEV_NUMERICS_CHI_GEOMETRY,
    }
    bad_repo_meta = {**good_meta, "source_repo": "forged-repo", "git_sha": "0" * 40}
    bare_can.with_suffix(".meta.json").write_text(json.dumps(bad_repo_meta), encoding="utf-8")
    with pytest.raises(ValueError, match="Pinned metadata"):
        load_kitaev_numerics_chi_anchors(bare_can)
    with pytest.raises(ValueError, match="Pinned metadata"):
        build_issue30_error_budget(chi_dat_path=bare_can)

    # Matching canonical sidecar passes pinned canonical verification
    bare_can.with_suffix(".meta.json").write_text(json.dumps(good_meta), encoding="utf-8")
    assert all(
        r.source_mode == "canonical_export" for r in load_kitaev_numerics_chi_anchors(bare_can)
    )

    # 4. Tampered table (N=8 chi_iso_111 doubled) fails canonical check & preserves real SHA in custom mode
    lines = can_bytes.decode("utf-8").splitlines()
    tampered_lines = [
        line.replace("2.154700538379 2.154700538379", "4.309401076758 2.154700538379", 1)
        if line.startswith("8 2 2 ")
        else line
        for line in lines
    ]
    tampered_dat = tmp_path / "tampered_chi.dat"
    tampered_dat.write_text("\n".join(tampered_lines) + "\n", encoding="utf-8")
    tampered_sha = hashlib.sha256(tampered_dat.read_bytes()).hexdigest()
    assert tampered_sha != KITAEV_NUMERICS_CHI_EXPORT_SHA256

    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        load_kitaev_numerics_chi_anchors(tampered_dat)
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        build_issue30_error_budget(chi_dat_path=tampered_dat)

    custom_budget = build_issue30_error_budget(
        chi_dat_path=tampered_dat, require_canonical_chi_hash=False
    )
    assert custom_budget.chi_source_mode == "custom_file"
    assert custom_budget.chi_source_sha256 == tampered_sha
    assert custom_budget.chi_source_sha256 != KITAEV_NUMERICS_CHI_EXPORT_SHA256
    assert custom_budget.chi_source_path == str(tampered_dat)

    # 5. Sibling .meta.json checksum mismatch rejected even in custom mode
    bad_meta = tampered_dat.with_suffix(".meta.json")
    bad_meta.write_text(json.dumps({"sha256": KITAEV_NUMERICS_CHI_EXPORT_SHA256}), encoding="utf-8")
    with pytest.raises(ValueError, match="Metadata SHA-256 mismatch"):
        load_kitaev_numerics_chi_anchors(tampered_dat, require_canonical_hash=False)

    # Matching .meta.json allows intentional custom_file loading
    bad_meta.write_text(json.dumps({"sha256": tampered_sha}), encoding="utf-8")
    custom_rows = load_kitaev_numerics_chi_anchors(tampered_dat, require_canonical_hash=False)
    assert all(
        r.source_sha256 == tampered_sha and r.source_mode == "custom_file" for r in custom_rows
    )
