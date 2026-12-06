"""MCMC autocorrelation, mixing certification, Thouless normalization, and zero-weight guards."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from math import exp, log, sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.special import ndtr, ndtri

from kitaev_mf.domain.qsl_bridge import (
    CARTESIAN_AXES,
    SO4_L,
    SO4_R,
    MajoranaBasis,
    extract_site_su2_expectations,
)


class ZeroPhysicalWeightError(RuntimeError):
    """Raised when a Gaussian parent state has zero (<= weight_tol) physical Gutzwiller weight."""

    def __init__(self, weight: float, threshold: float, context: str = "") -> None:
        self.weight = float(weight)
        self.threshold = float(threshold)
        suffix = f" ({context})" if context else ""
        super().__init__(
            f"Unphysical Gaussian state: physical Gutzwiller weight w={self.weight:.3e} "
            f"<= threshold {self.threshold:.3e}{suffix}"
        )


def bca_confidence_interval(
    values: NDArray[np.float64],
    *,
    confidence: float = 0.95,
    n_boot: int = 2000,
    seed: int = 12345,
    mid_p: bool = False,
) -> tuple[float, float]:
    """Compute non-parametric BCa confidence interval with degenerate-array and range guards."""
    arr = np.asarray(values, dtype=np.float64)
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise ValueError("bca_confidence_interval requires non-empty finite values.")
    if not (0.0 < confidence < 1.0):
        raise ValueError(f"confidence must lie strictly in (0, 1), got {confidence}")
    if n_boot < 1:
        raise ValueError(f"n_boot must be >= 1, got {n_boot}")
    n = arr.size
    if n < 2 or float(np.ptp(arr)) <= 1e-13 * max(1.0, float(np.abs(np.mean(arr)))):
        m = float(np.mean(arr))
        return m, m

    alpha = 0.5 * (1.0 - confidence)
    theta_hat = float(np.mean(arr))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_means = np.mean(arr[idx], axis=1)

    prop_less = (
        float(np.mean(boot_means < theta_hat) + 0.5 * np.mean(boot_means == theta_hat))
        if mid_p
        else float(np.mean(boot_means < theta_hat))
    )
    prop_less = min(max(prop_less, 0.5 / n_boot), 1.0 - 0.5 / n_boot)
    z0 = float(ndtri(prop_less))

    total = float(np.sum(arr))
    jack = (total - arr) / float(n - 1)
    jack_mean = float(np.mean(jack))
    diff = jack_mean - jack
    denom = float(np.sum(diff * diff)) ** 1.5
    acc = float(np.sum(diff**3)) / (6.0 * denom) if denom > 1e-30 else 0.0

    def _adj_q(z_a: float) -> float:
        numer = z0 + z_a
        denom_q = 1.0 - acc * numer
        if abs(denom_q) < 1e-12:
            return alpha if z_a < 0.0 else 1.0 - alpha
        return float(ndtr(z0 + numer / denom_q))

    q_low = float(np.clip(_adj_q(float(ndtri(alpha))), 0.0, 1.0))
    q_high = float(np.clip(_adj_q(float(ndtri(1.0 - alpha))), 0.0, 1.0))
    lo, hi = np.quantile(boot_means, [q_low, q_high])
    return float(lo), float(hi)


def complex_pfaffian(matrix: NDArray[np.complex128], tol: float = 1e-14) -> complex:
    """Compute the complex Pfaffian Pf(M) via skew-symmetric Parlett-Reid pivoting."""
    n = matrix.shape[0]
    if n == 0:
        return 1.0 + 0.0j
    if n % 2 != 0:
        return 0.0 + 0.0j
    m = matrix.astype(np.complex128, copy=True)
    pf = 1.0 + 0.0j
    for k in range(0, n, 2):
        col = int(np.argmax(np.abs(m[k + 1 :, k]))) + k + 1
        pivot = m[k, col]
        if abs(pivot) < tol:
            return 0.0 + 0.0j
        if col != k + 1:
            m[[k + 1, col], k:] = m[[col, k + 1], k:]
            m[k:, [k + 1, col]] = m[k:, [col, k + 1]]
            pf = -pf
        pf *= pivot
        if k + 2 < n:
            b0 = m[k, k + 2 :]
            b1 = m[k + 1, k + 2 :]
            m[k + 2 :, k + 2 :] += (np.outer(b1, b0) - np.outer(b0, b1)) / pivot
    return complex(pf)


def compute_thouless_physical_weight(
    ref: NDArray[np.int8],
    z_eff: NDArray[np.complex128],
    *,
    weight_tol: float = 1e-14,
    raise_on_zero_weight: bool = False,
) -> tuple[NDArray[np.complex128], float]:
    """Contract exact 2^N Thouless amplitudes and absolute physical weight w = <Phi|P_G|Phi>.

    Uses Onishi's exact normalization ``|<ref|Phi>|^2 = det(I_{2N} + Z^dagger Z)^{-1/2}``
    evaluated in log-space via ``slogdet`` to avoid overflow. Returns ``(psi_norm, weight)``
    where ``psi_norm`` is unit-normalized whenever ``weight > weight_tol``.
    """
    n_sites = ref.size
    if n_sites > 14:
        raise ValueError("Exact 2^N contraction bounded to N <= 14; use VMC for N >= 16.")
    psi_raw = np.empty(1 << n_sites, dtype=np.complex128)
    for tau in range(1 << n_sites):
        j_idx = [
            m for s in range(n_sites) if ((tau >> s) & 1) != int(ref[s]) for m in (2 * s, 2 * s + 1)
        ]
        psi_raw[tau] = complex_pfaffian(z_eff[np.ix_(j_idx, j_idx)])

    n_jw = 2 * n_sites
    gram = np.eye(n_jw, dtype=np.complex128) + z_eff.conj().T @ z_eff
    sign, logdet = np.linalg.slogdet(gram)
    if sign.real <= 0.0 or not np.isfinite(logdet):
        raise ValueError("Thouless Gram matrix I + Z^dagger Z failed positive-definiteness check.")

    max_abs = float(np.max(np.abs(psi_raw)))
    if max_abs <= 0.0:
        weight = 0.0
    else:
        scaled = psi_raw / max_abs
        log_norm_sq = 2.0 * log(max_abs) + log(float(np.sum(np.abs(scaled) ** 2)))
        log_weight = log_norm_sq - 0.5 * float(logdet)
        weight = float(exp(log_weight)) if log_weight > -700.0 else 0.0

    if weight <= weight_tol:
        if raise_on_zero_weight:
            raise ZeroPhysicalWeightError(weight, weight_tol, context=f"N={n_sites} Thouless")
        return np.zeros(1 << n_sites, dtype=np.complex128), weight

    norm_val = float(np.linalg.norm(psi_raw))
    return np.asarray(psi_raw / norm_val, dtype=np.complex128), weight


@dataclass(frozen=True, slots=True)
class AutocorrelationDiagnostics:
    """Multi-chain MCMC autocorrelation, equilibration, acceptance, and mixing certification.

    Convention reconciliation with ``contracts/qsl_metrology_guidelines.md``:
    - ``g_sokal = 1 + 2 sum_{k>=1} rho(k) = 2 * tau_int_wolff`` (statistical inefficiency >= 1).
    - ``tau_int_wolff = g_sokal / 2`` so ``n_eff_sokal = N_tot / (2 * tau_int_wolff) = N_tot / g_sokal``.
    - ``g_ips_geyer`` uses Geyer's Initial Positive Sequence on the grand-mean PSD autocovariance.

    Mixing certification (``W5-01``):
    - ``mixing_verified`` is ``True`` only when Metropolis proposals actually move chains
      (``acc_rate_1flip > 0`` or ``acc_rate_2flip > 0``, and ``n_unique_configs != 1``),
      the energy trace is non-degenerate, and ``split_rhat`` is finite and ``<= rhat_threshold``.
    - On zero-acceptance / disconnected-support traps or zero-width identical chains,
      ``split_rhat`` is ``float("nan")`` rather than silently certified as ``1.0``, and
      ``mixing_verified`` is ``False`` with an explicit ``mixing_status``.
    """

    g_sokal: float
    tau_int_wolff: float
    g_ips_geyer: float
    n_eff_sokal: float
    n_eff_ips: float
    split_rhat: float
    mcse_chains: float
    mcse_autocorr: float
    acc_rate_1flip: float
    acc_rate_2flip: float
    n_unique_configs: int | None = None
    mixing_verified: bool = False
    mixing_status: str = "unverified"


def _integrated_autocorr(series: NDArray[np.float64], *, max_lag: int | None = None) -> float:
    """Positive initial-sequence Sokal inefficiency g = 1 + 2 sum rho_k = 2 * tau_int_wolff."""
    n = series.size
    if n < 8:
        return 1.0
    var = float(np.var(series))
    if var <= 1e-24:
        return 1.0
    centered = series - float(np.mean(series))
    lag_cap = max(1, n // 4) if max_lag is None else min(n - 1, max(1, max_lag))
    tau_int = 1.0
    for lag in range(1, lag_cap + 1):
        rho = float(np.dot(centered[:-lag], centered[lag:]) / ((n - lag) * var))
        if rho <= 0.0:
            break
        tau_int += 2.0 * rho
    return max(1.0, tau_int)


def compute_chain_diagnostics(
    samples_2d: NDArray[np.float64],
    *,
    acc_rate_1flip: float = 0.0,
    acc_rate_2flip: float = 0.0,
    n_unique_configs: int | None = None,
    rhat_threshold: float = 1.05,
) -> AutocorrelationDiagnostics:
    """Compute Sokal/Wolff/Geyer-IPS autocorrelation, split-Rhat, MCSE, and mixing certification."""
    arr = np.asarray(samples_2d, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] < 1 or arr.shape[1] < 2:
        raise ValueError(f"Expected 2D array (n_chains >= 1, n_samples >= 2), got {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError("Chain sample array must contain finite values.")

    n_chains, n_samples = arr.shape
    n_tot = float(n_chains * n_samples)
    grand_mean = float(np.mean(arr))
    overall_std = float(np.std(arr))
    acc_1 = float(acc_rate_1flip)
    acc_2 = float(acc_rate_2flip)
    moved = (acc_1 > 0.0 or acc_2 > 0.0) and (n_unique_configs is None or n_unique_configs >= 2)

    if overall_std <= 1e-13 * max(1.0, abs(grand_mean)):
        if not moved:
            return AutocorrelationDiagnostics(
                g_sokal=float("nan"),
                tau_int_wolff=float("nan"),
                g_ips_geyer=float("nan"),
                n_eff_sokal=0.0,
                n_eff_ips=0.0,
                split_rhat=float("nan"),
                mcse_chains=0.0,
                mcse_autocorr=0.0,
                acc_rate_1flip=acc_1,
                acc_rate_2flip=acc_2,
                n_unique_configs=n_unique_configs,
                mixing_verified=False,
                mixing_status="unverified_zero_acceptance",
            )
        return AutocorrelationDiagnostics(
            g_sokal=1.0,
            tau_int_wolff=0.5,
            g_ips_geyer=1.0,
            n_eff_sokal=float("nan"),
            n_eff_ips=float("nan"),
            split_rhat=float("nan"),
            mcse_chains=0.0,
            mcse_autocorr=0.0,
            acc_rate_1flip=acc_1,
            acc_rate_2flip=acc_2,
            n_unique_configs=n_unique_configs,
            mixing_verified=False,
            mixing_status="unverified_zero_variance_energy",
        )

    g_sokal = float(np.mean([_integrated_autocorr(arr[c]) for c in range(n_chains)]))
    tau_wolff = 0.5 * g_sokal

    # Grand-mean multi-chain 1/L PSD autocovariance + Geyer Initial Positive Sequence (IPS)
    centered = arr - grand_mean
    gamma0 = float(np.mean(centered * centered))
    max_lag = min(n_samples - 1, max(2, n_samples // 2))
    rho_psd = np.empty(max_lag + 1, dtype=np.float64)
    rho_psd[0] = 1.0
    for lag in range(1, max_lag + 1):
        cov_lag = float(np.mean(np.sum(centered[:, :-lag] * centered[:, lag:], axis=1) / n_samples))
        rho_psd[lag] = cov_lag / gamma0

    gamma_sum = 0.0
    m_pair = 0
    while 2 * m_pair + 1 <= max_lag:
        pair_val = float(rho_psd[2 * m_pair] + rho_psd[2 * m_pair + 1])
        if pair_val <= 0.0:
            break
        gamma_sum += pair_val
        m_pair += 1
    g_ips = max(1.0, -1.0 + 2.0 * gamma_sum)

    half = n_samples // 2
    if half >= 2:
        split_chains = np.vstack([arr[:, :half], arr[:, n_samples - half :]])
        m_split = split_chains.shape[0]
        w_var = float(np.mean(np.var(split_chains, axis=1, ddof=1)))
        b_var = float(half * np.var(np.mean(split_chains, axis=1), ddof=1)) if m_split > 1 else 0.0
        if w_var <= 1e-28:
            split_rhat = float("nan") if b_var <= 1e-28 else float("inf")
        else:
            var_plus = ((half - 1.0) / float(half)) * w_var + b_var / float(half)
            split_rhat = float(sqrt(max(1.0, var_plus / w_var)))
    else:
        split_rhat = float("nan")

    chain_means = np.mean(arr, axis=1)
    mcse_chains = (
        float(np.std(chain_means, ddof=1) / sqrt(float(n_chains))) if n_chains > 1 else 0.0
    )
    n_eff_sokal = n_tot / g_sokal
    n_eff_ips = n_tot / g_ips

    if not moved:
        mixing_verified = False
        mixing_status = "unverified_zero_acceptance"
    elif not np.isfinite(split_rhat) or split_rhat > rhat_threshold:
        mixing_verified = False
        mixing_status = "unverified_high_rhat"
    else:
        mixing_verified = True
        mixing_status = "verified"

    return AutocorrelationDiagnostics(
        g_sokal=g_sokal,
        tau_int_wolff=tau_wolff,
        g_ips_geyer=g_ips,
        n_eff_sokal=n_eff_sokal,
        n_eff_ips=n_eff_ips,
        split_rhat=split_rhat,
        mcse_chains=mcse_chains,
        mcse_autocorr=overall_std / sqrt(max(1.0, n_eff_ips)),
        acc_rate_1flip=acc_1,
        acc_rate_2flip=acc_2,
        n_unique_configs=n_unique_configs,
        mixing_verified=mixing_verified,
        mixing_status=mixing_status,
    )


@dataclass(frozen=True, slots=True)
class LocalGaugeLeakageCertificate:
    """Site-resolved physical spin, gauge moment, parity, leakage, and Casimir certificate."""

    site_m: NDArray[np.float64]
    site_q: NDArray[np.float64]
    site_d_expect: NDArray[np.float64]
    site_leakage: NDArray[np.float64]
    site_casimir: NDArray[np.float64]
    bloch_gauge_norm_sq: NDArray[np.float64]
    formula_vs_pfaffian_max_err: float
    max_gauge_first_moment: float
    mean_leakage: float
    total_casimir: float


def _pfaffian_4x4(mat: NDArray[np.float64]) -> float:
    """Closed-form Pfaffian of a 4x4 real skew-symmetric matrix."""
    return float(mat[0, 1] * mat[2, 3] - mat[0, 2] * mat[1, 3] + mat[0, 3] * mat[1, 2])


def extract_onsite_blocks(omega: NDArray[np.float64]) -> NDArray[np.float64]:
    """Extract (N, 4, 4) diagonal on-site skew blocks from a (4N, 4N) Majorana covariance."""
    arr = np.asarray(omega, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1] or arr.shape[0] % 4 != 0:
        raise ValueError(f"Expected (4N, 4N) covariance matrix, got shape {arr.shape}")
    n_sites = arr.shape[0] // 4
    blocks = np.empty((n_sites, 4, 4), dtype=np.float64)
    for s in range(n_sites):
        blk = arr[4 * s : 4 * s + 4, 4 * s : 4 * s + 4]
        blocks[s] = 0.5 * (blk - blk.T)
    return blocks


def spin_lift_matrix(
    axis: int,
    eta: float = -1.0,
    *,
    c_matrix: NDArray[np.float64] | None = None,
    basis: MajoranaBasis = "kitaev_mf",
) -> NDArray[np.float64]:
    """Return 4x4 skew matrix ``X^a`` for Pauli lift ``2(S_phys^a + sum_b C^{ab} G_v2^b)``."""
    if axis not in (1, 2, 3):
        raise ValueError(f"axis must be in {{1, 2, 3}}, got {axis}")
    ax = CARTESIAN_AXES[axis - 1]
    if basis == "kitaev_mf":
        spin_mats, gauge_mats = SO4_R, SO4_L
    elif basis == "conventions_v2":
        spin_mats, gauge_mats = SO4_L, SO4_R
    else:
        raise ValueError(f"Unsupported basis {basis!r}")
    if c_matrix is None:
        return np.asarray(spin_mats[ax] + float(eta) * gauge_mats[ax], dtype=np.float64)
    c_arr = np.asarray(c_matrix, dtype=np.float64)
    if c_arr.shape != (3, 3):
        raise ValueError(f"c_matrix must have shape (3, 3), got {c_arr.shape}")
    out = np.array(spin_mats[ax], dtype=np.float64, copy=True)
    for b_idx, b_ax in enumerate(CARTESIAN_AXES):
        coeff = float(c_arr[axis - 1, b_idx])
        if coeff != 0.0:
            out += coeff * gauge_mats[b_ax]
    return out


def compute_local_gauge_leakage(
    v_or_omega: NDArray[np.float64],
    *,
    basis: MajoranaBasis = "kitaev_mf",
) -> LocalGaugeLeakageCertificate:
    """Compute exact local leakage ``ell_j = (1 - <D_j>)/2 = 1/2 - 2|m_j|^2 + 2|q_j|^2``."""
    arr = np.asarray(v_or_omega, dtype=np.float64)
    if arr.ndim == 2 and arr.shape == (4, 4):
        v_sites = arr[np.newaxis, :, :]
    elif arr.ndim == 2 and arr.shape[0] == arr.shape[1] and arr.shape[0] % 4 == 0:
        v_sites = extract_onsite_blocks(arr)
    elif arr.ndim == 3 and arr.shape[1:] == (4, 4):
        v_sites = arr
    else:
        raise ValueError(f"Expected (4,4), (N,4,4), or (4N,4N) array, got shape {arr.shape}")

    n_sites = v_sites.shape[0]
    pf_sign = -1.0 if basis == "kitaev_mf" else +1.0
    site_m = np.empty((n_sites, 3), dtype=np.float64)
    site_q = np.empty((n_sites, 3), dtype=np.float64)
    site_d = np.empty(n_sites, dtype=np.float64)
    site_ell = np.empty(n_sites, dtype=np.float64)
    site_cas = np.empty(n_sites, dtype=np.float64)
    norm_sq = np.empty(n_sites, dtype=np.float64)
    max_err = 0.0

    for s in range(n_sites):
        dec = extract_site_su2_expectations(v_sites[s], basis=basis)
        site_m[s] = dec.spin_s
        site_q[s] = dec.gauge_g
        d_val = pf_sign * _pfaffian_4x4(v_sites[s])
        ell_pf = 0.5 * (1.0 - d_val)
        m2 = float(np.dot(dec.spin_s, dec.spin_s))
        q2 = float(np.dot(dec.gauge_g, dec.gauge_g))
        ell_formula = 0.5 - 2.0 * m2 + 2.0 * q2
        max_err = max(max_err, abs(ell_pf - ell_formula))
        site_d[s] = d_val
        site_ell[s] = ell_formula
        site_cas[s] = 0.75 * ell_formula
        norm_sq[s] = 4.0 * (m2 + q2)

    return LocalGaugeLeakageCertificate(
        site_m=site_m,
        site_q=site_q,
        site_d_expect=site_d,
        site_leakage=site_ell,
        site_casimir=site_cas,
        bloch_gauge_norm_sq=norm_sq,
        formula_vs_pfaffian_max_err=float(max_err),
        max_gauge_first_moment=float(np.max(np.abs(site_q))),
        mean_leakage=float(np.mean(site_ell)),
        total_casimir=float(np.sum(site_cas)),
    )


def compute_gaussian_physical_weight_pfaffian(
    omega: NDArray[np.float64],
    *,
    basis: MajoranaBasis = "kitaev_mf",
) -> float:
    """Exact Pfaffian subset-sum weight ``w = <P_G>_Omega = 2^{-N} sum_S s^{|S|} Pf(Omega_S)``."""
    arr = np.asarray(omega, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] != arr.shape[1] or arr.shape[0] % 4 != 0:
        raise ValueError(f"Expected (4N, 4N) covariance matrix, got shape {arr.shape}")
    n_sites = arr.shape[0] // 4
    if n_sites > 14:
        raise ValueError("Exact 2^N Pfaffian subset sum bounded to N <= 14.")
    if float(np.max(np.abs(arr + arr.T))) > 1e-10:
        raise ValueError("Covariance matrix must be skew-symmetric.")
    skew = 0.5 * (arr - arr.T)
    pf_sign = -1.0 if basis == "kitaev_mf" else +1.0

    total = 1.0
    for k in range(1, n_sites + 1):
        sign_k = pf_sign**k
        for subset in combinations(range(n_sites), k):
            idx = [4 * s + mu for s in subset for mu in range(4)]
            sub = skew[np.ix_(idx, idx)]
            pf_val = (
                _pfaffian_4x4(sub)
                if k == 1
                else float(complex_pfaffian(sub.astype(np.complex128)).real)
            )
            total += sign_k * pf_val
    return float(total / float(1 << n_sites))


__all__ = [
    "AutocorrelationDiagnostics",
    "LocalGaugeLeakageCertificate",
    "ZeroPhysicalWeightError",
    "_integrated_autocorr",
    "bca_confidence_interval",
    "complex_pfaffian",
    "compute_chain_diagnostics",
    "compute_gaussian_physical_weight_pfaffian",
    "compute_local_gauge_leakage",
    "compute_thouless_physical_weight",
    "extract_onsite_blocks",
    "spin_lift_matrix",
]
