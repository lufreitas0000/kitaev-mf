# Project Horizon — `kitaev-mf`

**Authority:** Intra-project ordered milestone horizon (`Phase -> Milestone -> Wave`) for `kitaev-mf`. Current active sprint gate lives in [`CURRENT_SPRINT.md`](CURRENT_SPRINT.md); incubating research questions live in [`BACKLOG.md`](BACKLOG.md); cross-repository QSL hierarchy (`L0–L3`) lives in [`../GUIDING_QUESTIONS.md`](../GUIDING_QUESTIONS.md).

---

## Horizon 1 (`RECON-20261116`, Phase 1 Foundation) — Reconciled on Linear `main` (**Completed**)

- Verified `A01`–`A20` Clifford/CAR algebra, `Gr(4, 8)` & `8N` real skew-symmetric Grassmannian manifold solvers, cubic Newton–Schulz matrix sign purification, Parlett–Reid 12-Majorana plaquette Pfaffians, KKT post-spinodal audit (`h_{c2}^+ = 0.400`), two-vison attractive branch-cut potential `K-020`, and Living Lab Book / Monograph (`K-001`–`K-023`).
- External Spin-ED and 2-RDM SDP responsibilities are delegated cleanly to [`kitaev-numerics`](../kitaev-numerics/) via provenance-stamped `data/external/` contracts (`ADR-003`).

---

## Horizon 2 (`M2.1` / `Wave 1` — `HC-01..03` Executed & PI-Ratified) — **Completed**

- **`Wave 1` Pre-Registered Checks (`doc/hypotheses/HC-01.yaml`–`HC-03.yaml`, Rule 08 PI-ratified 2026-12-02):**
  1. `HC-01` (`K-024`, `IDEA-001` & `K-019-A`): Executed Feshbach–Schur continuum decomposition (`c_MF^cont = 10.641666`, `p = 2.999694`, `||lambda*||/h = 2.237814`), isolating KKT $\lambda^* G_{QQ}$ activation and $PQ$ Hartree screening (`<= 4.04e-15` without $\lambda^*$; microscopic $C_{\mathrm{phys}}$ tracked separately under `kitaev-walk-geometry#16` / `kitaev-mf#12` / `#30`).
  2. `HC-02` (`K-025`, `IDEA-003` & `K-023`): Verified `24/24` $E_{\mathrm{SDP}}^{\mathrm{cert}} \le E_0^{\mathrm{ED}} \le E_{\mathrm{proj}}$ bounds across $N \in \{8, 12, 18\}$ with 50-chain $\mathrm{BC}_a$ 95% CIs and Zero-Variance $h=0$ exact projection (`-0.8166902250` on $N=12$).
  3. `HC-03` (`K-026`, `M2` Vison–Vison Potential & MZM Scaling): Verified `< 4.4e-9` static chiral match to `kitaev-walk-geometry:HC-11` (`kappa_static = kappa_KWG/2`), converged 94 stratified chiral points ($L \in \{8..20\}$), and resolved the monotone-fit ambiguity via Wave-2C's Lahtinen period-3 oscillatory envelope.

---

## Horizon 3 (`M2.2` / `Wave 2` — `v0.3.0` RC Complete; Q1 Feature Freeze Pending Foundational Consolidation)

- **`Wave 2` (`M2.2` `v0.3.0` RC — Awaiting Cross-Vendor `W5-Release` & `⭐ PI` `R3` Merge, `#32`):**
  1. **Wave-2A (`K-027`, `#25`):** Cross-QSL `conventions-v2.0` `qsl_bridge.py` (`P_0 = diag(-1,1,1,1)`) verified on 16-state & 4096-state Fock spaces (`< 1e-13`).
  2. **Wave-2B (`K-028`, `HC-02`):** Exact Thouless $\mathrm{SU}(2)^N$ block-diagonality (`< 1e-14`), 1-QP parity-repaired flux-sector Gutzwiller projection, and 50-chain VMC stability (`split_rhat <= 1.016`).
  3. **Wave-2C (`K-029`, `Q-L2-1`, `HC-03`):** Exact Zero-Variance $V_{\mathrm{proj}}(R,L)$ to $N=128$ (deconfinement $\Delta\mathrm{BIC}=+17.24$), Lahtinen oscillatory MZM envelope ($\Delta\mathrm{BIC} \in [+18.70, +64.24]$), `58/58` bond-disorder trapping, and deterministic single-vacancy KKT crossing boundary.
- **Q1 Feature Freeze — Foundational Consolidation Gates (Pre-Wave 3):**
  - `#27` (`F0–F4`): Exact Fock/Pfaffian Gaussian obstruction, Heisenberg-dimer zero-weight counterexample, absolute projection weight $w$, and matched-parent PAV vs VAP audit.
  - `#29` & `#30`: KKT physics validation checklist (`A01–G10`, Draft PR `#31`), Zeeman-extension multiplier audit (`A05`), constrained primal tangent Hessian (`A07/F06`), and physical susceptibility / weak-field cubic-gap error budget (ingesting `kitaev-numerics#31` and `kitaev-walk-geometry#16`).
  - `#12` & `#8`: Finite-torus parity closure (`TODO(Lu)` choices) and restricted-manifold representation theory.

---

## Horizon 4 (`Wave 3` — Post-Consolidation Finite-Temperature, Dynamical Response & Extended $K\text{–}J\text{–}\Gamma\text{–}\Gamma'$)

- **Thermodynamics & Projected Finite-$T$:** Static thermodynamics $C_v(T)/T$, $S(T)$ across $T_L \approx 0.012$ and $T_H \approx 0.375$, and projected finite-$T$ density-matrix formulation (`#27 F6`).
- **Extended Kitaev & Material Bilayers:** Port corrected versioned `v2` symbolic $(J, K, \Gamma, \Gamma')$ + fourth-order ring-exchange tensors from [`kitaev-derivation`](../kitaev-derivation/) (strictly after `kitaev-derivation#8` resolves the `X-01` ring-axis erratum) into multi-orbital `scMFT` supercells and coordinate material-regime bilayers with [`ksl-sc-bilayer`](../ksl-sc-bilayer/).
