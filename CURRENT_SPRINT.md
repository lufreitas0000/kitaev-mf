# Current sprint — M2.2 Wave 2 (`v0.3.0` RC) & Q1 Feature Freeze

Owning milestone: M2.2
**Owning wave: Wave 2 (`v0.3.0` Release Candidate) — Q1 Feature Freeze pending Foundational Consolidation.** Active task status is owned by [PROJECT_STATE.yaml](PROJECT_STATE.yaml); this note explains current sprint scope.

## Completed Wave 2 Deliverables (`v0.3.0` RC)

- **Wave-2A (`UOW-01/02`, `K-027`, `#25`):** Codified cross-QSL `conventions-v2.0` boundary port (`src/kitaev_mf/domain/qsl_bridge.py`, `CONVENTIONS.md`) with parity involution $P_0 = \operatorname{diag}(-1,1,1,1)$ verified to `< 1e-13` on 16-state and 4096-state Fock spaces (`w5_uow_02_abfa27020105.json` `APPROVE`).
- **Wave-2B (`UOW-03/04`, `K-028`, `HC-02`):** Proved and verified physical-reference Thouless $\mathrm{SU}(2)^N$ block-diagonality (`< 1e-14`), exact 1-QP parity-repaired flux-sector Gutzwiller projection (`N=8, 12, 18`), and 50-chain VMC stability (`split_rhat <= 1.016`; `w5_uow_04_3a987df3716b.json` `APPROVE`).
- **Wave-2C (`UOW-05/06`, `K-029`, `Q-L2-1`, `HC-03`):** Verified exact projected two-vison binding $V_{\mathrm{proj}}(R, L)$ to $N=128$ (4-point $L=8$ $\Delta\mathrm{BIC} = +17.24$ against fixed $\sigma_0 = 0.20$ tension, sensitivity $-3.75$ at $\sigma_0 = 0.02$, BIC-based approximation $\exp(\Delta\mathrm{BIC}/2) \approx 5{,}531$), fitted the Lahtinen period-3 oscillatory Majorana envelope on Wave-2C $L \le 15$ runs ($\Delta\mathrm{BIC} \in [+18.70, +64.24]$ over monotone exponential; $L=20$ & $1/\kappa$ scaling pending), confirmed `58/58` bond-disordered two-vison trapping, and reproduced the fixed-bulk $C_3$-symmetric single-vacancy gauge jump at $L=4, h=0.10$ (`w5_uow_06_4c9c7ddb8035.json`).
- **Wave-2 RC Prep (`UOW-07/08`, `#32`):** Replaced chaotic vacancy DIIS probe with deterministic $C_3$-symmetric scan (`< 1e-15` across `numpy==2.5.4/2.5.5`), hardened `qsl_bridge` guards, synced Governance `v4.1.0` from `main`, bumped `__version__ = "0.3.0"`, pinned single-threaded BLAS/OpenMP in `Makefile`, imported `w5_uow_08_5a58a98ca8d5.json` (`APPROVE`), and locked PI-ratified Rule 08 thresholds on `HC-01..03.yaml`.

## Q1 Feature Freeze — Pending Foundational Consolidation

New Wave-3 feature development (finite-$T$ sweeps, extended $K\text{–}J\text{–}\Gamma\text{–}\Gamma'$ supercells) is frozen pending:

1. **Release Gate (`#32`):** Genuine cross-vendor (`anthropic`/`openai`) `W5-Release` audit and `⭐ PI` `R3` merge of `v0.3.0` into `main` (plus post-release rebase of Draft PR `#31`).
2. **P0 Foundational Consolidation:** `#27` (`F0–F2`: Gaussian representability obstruction, Heisenberg-dimer zero-weight counterexample, and absolute projection weight $w$), `#29` (`A05`: Zeeman-extension multiplier absorption & KKT validation crosswalk), `#30` (physical susceptibility / weak-field cubic-gap error budget after `kitaev-numerics#31` and `kitaev-walk-geometry#16`), and `#12` (`TODO(Lu)` choices).
3. **Upstream Quarantine (`X-01`):** Quarantine `kitaev-derivation` fourth-order `k_ring_wp` exports (`b6b7b02`) until `kitaev-derivation#8` issues its corrected `(y,z,x,y,z,x)` `v2` erratum.

## Next decision / stop conditions

Await genuine cross-vendor `W5-Release` review and `⭐ PI` `R3` authorization to merge `v0.3.0` (`research/wave-2-gutzwiller-and-ports`) into `main`. Longer-horizon items live in [BACKLOG.md](BACKLOG.md) and [HORIZON.md](HORIZON.md); obstructions live in [LOG_DISCOVERY_AND_PIVOTS.md](LOG_DISCOVERY_AND_PIVOTS.md).
