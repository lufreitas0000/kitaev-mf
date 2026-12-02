"""MCMC autocorrelation, mixing certification, and degenerate-chain guards for Gutzwiller VMC."""

from __future__ import annotations

from dataclasses import dataclass
from math import sqrt

import numpy as np
from numpy.typing import NDArray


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


__all__ = [
    "AutocorrelationDiagnostics",
    "_integrated_autocorr",
    "compute_chain_diagnostics",
]
