---
id: T14
title: "Feshbach Projectors, Resolvent Domain, and Eliminated-Block Operator Bounds"
status: blocked
date: 2026-11-07
questions:
  - "How are the exact physical Feshbach projectors P_ff and Q_flux defined on the physical spin Hilbert space and Majorana sector space?"
  - "What are the exact physical flux thresholds E_0, E_Q^min, and Delta_flux on finite geometries?"
  - "What is the analytical proof that external low-energy windows E <= E_0 + Lambda lie in the resolvent set rho(Q H_K Q) with bounded operator norm?"
  - "Why is the global operator norm condition ||Q V Q|| < Delta_flux fallacious in the thermodynamic limit, and how does linked-cluster locality restore perturbative control?"
  - "How do the resolvent bounds scale across finite honeycomb tori L in {4, 6, 8, 10, 12}?"
depends_on:
  - "doc/rnd/exact-perturbation-theory/t12_matter_parity_selection_rule.md"
  - "doc/rnd/exact-perturbation-theory/t13_exact_matter_solver_and_vison_extrapolation.md"
  - "doc/rnd/exact-perturbation-theory/notes/03_low_energy_projector_and_feshbach.md"
contracts:
  - "B-030"
  - "B-031"
  - "B-032"
  - "B-033"
artifacts:
  - "src/kitaev_mf/services/feshbach.py"
  - "test/unit/test_feshbach_bounds.py"
---

> **W001 Foundation Audit (`W001-FND-02..05`) & Track F4-02 Contract Repair (`kitaev-mf#12`):** Original historical text below is preserved for provenance. Findings `W001-FND-02` ($P V P = 0 \not\implies H_{\mathrm{eff}}^{(2)} = 0$), `W001-FND-03` (joint $P_{\mathrm{ff}}$, energy-shift covariance retaining genuine zeros, fixed $(P, Q)$ labels without swapping, explicit $E \in \rho(Q H_0 Q)$ pole-crossing rejection, and exhaustive vs sampled $Q_{\mathrm{flux}}$ gaps), and `W001-FND-05` (standard Pauli Zeeman $V_y = -\sigma_y$) are repaired and unit-tested in `src/kitaev_mf/services/exact_pt_contracts.py`, `src/kitaev_mf/services/exact_pt_spin_oracles.py`, and `test/unit/test_issue12_exact_pt_contracts.py` (see Section 4). Finding `W001-FND-04` (bulk third-order coefficient $C_{\mathrm{phys}}$ beyond uncontrolled static scalar denominators) remains blocked on `X-05` (`kitaev-walk-geometry#16`).

# T14: Feshbach Projectors, Resolvent Domain, and Eliminated-Block Operator Bounds

## 1. Physical Projectors and Flux Thresholds (B-030, B-031)

### 1.1 Projector Decomposition
Let $\mathcal{H}_{\text{phys}}$ be the physical spin Hilbert space of dimension $2^{2N}$. The mutually orthogonal, complete projectors onto the flux-free and vortex sectors are defined by
$$
P_{\text{ff}} = \prod_p \frac{1 + W_p}{2}, \qquad Q_{\text{flux}} = \mathbf{I} - P_{\text{ff}},
$$
satisfying
$$
P_{\text{ff}}^2 = P_{\text{ff}}, \quad Q_{\text{flux}}^2 = Q_{\text{flux}}, \quad P_{\text{ff}} Q_{\text{flux}} = 0, \quad P_{\text{ff}} + Q_{\text{flux}} = \mathbf{I}.
$$
Because the Kitaev Hamiltonian strictly commutes with all hexagonal plaquette operators, $[H_K, W_p] = 0$, the unperturbed Hamiltonian is strictly block-diagonal:
$$
P_{\text{ff}} H_K Q_{\text{flux}} = 0, \qquad Q_{\text{flux}} H_K P_{\text{ff}} = 0.
$$

### 1.2 Spectral Edges and Physical Flux Gap
Define the physical flux-free ground-state energy:
$$
E_0 = \inf \sigma(P_{\text{ff}} H_K P_{\text{ff}}),
$$
and the bottom of the eliminated vortex block:
$$
E_Q^{\min} = \inf \sigma(Q_{\text{flux}} H_K Q_{\text{flux}}).
$$
The exact physical flux excitation gap is
$$
\Delta_{\text{flux}} = E_Q^{\min} - E_0 > 0.
$$
On finite honeycomb tori with physical parity projection across all topological boundary twist sectors $\boldsymbol{\tau} \in \{\pm 1\}^2$, $\Delta_{\text{flux}}(L) \in [0.179, 0.315] \, K$ for $L \in \{4, 6, 8, 10, 12\}$, extrapolating to $\Delta_{\text{flux}}^\infty \approx 0.300 K$ in the infinite-separation limit.

---

## 2. Resolvent Domain and Operator Norm Bounds (B-032)

### 2.1 Resolvent Set Invariant
Consider an external energy window $E \le E_0 + \Lambda$ with cutoff $\Lambda < \Delta_{\text{flux}}$.
The spectral distance from $E$ to the spectrum of the eliminated self-adjoint block $Q_{\text{flux}} H_K Q_{\text{flux}}$ is:
$$
\operatorname{dist}(E, \sigma(Q_{\text{flux}} H_K Q_{\text{flux}})) = \inf_{\lambda \in \sigma(Q H_K Q)} |\lambda - E| = E_Q^{\min} - E \ge \Delta_{\text{flux}} - \Lambda = \delta > 0.
$$
Consequently:
1. $E \in \rho(Q_{\text{flux}} H_K Q_{\text{flux}})$ (the resolvent set) unconditionally for all $E \le E_0 + \Lambda$.
2. The eliminated-block resolvent $R_Q(E) = (E - Q_{\text{flux}} H_K Q_{\text{flux}})^{-1}$ is a bounded, self-adjoint operator on the $Q$-subspace.
3. Its exact operator norm equals the spectral radius:
$$
\|R_Q(E)\| = \frac{1}{\operatorname{dist}(E, \sigma(Q_{\text{flux}} H_K Q_{\text{flux}}))} = \frac{1}{E_Q^{\min} - E} \le \frac{1}{\delta}.
$$
At the ground-state energy $E = E_0$ ($\Lambda = 0$), the bound is exact and tight:
$$
\|R_Q(E_0)\| = \frac{1}{\Delta_{\text{flux}}}.
$$

---

## 3. Demarcation of the Extensive Operator-Norm Fallacy (B-033)

### 3.1 The Fallacy of Global $\|Q V Q\|$ Smallness
In naive text-book presentations of Schrieffer–Wolff perturbation theory, one asserts that the perturbed resolvent
$$
R_Q(E, V) = (E - Q(H_K + V)Q)^{-1} = R_Q(E) \sum_{n=0}^\infty \left[ Q V Q R_Q(E) \right]^n
$$
converges if the operator norm satisfies the smallness condition:
$$
\|Q V Q R_Q(E)\| \le \|V\| \|R_Q(E)\| < 1 \iff \|V\| < \Delta_{\text{flux}}.
$$
However, for a uniform Zeeman magnetic field $\mathbf{h}$, the perturbation is extensive:
$$
V = -\sum_{j=1}^{2N} \mathbf{h} \cdot \boldsymbol{\sigma}_j \implies \|V\| = 2N \|\mathbf{h}\|.
$$
In the thermodynamic limit $N \to \infty$, $\|V\| \to \infty$ for any arbitrarily small $h > 0$. Therefore:
$$
\lim_{N\to\infty} \frac{\|V\|}{\Delta_{\text{flux}}} = \infty.
$$
The global operator-norm smallness condition is **mathematically impossible** to satisfy for an extensive many-body system.

### 3.2 Resolution via Linked-Cluster Locality
The perturbative series for low-energy effective operators $H_{\text{eff}}$ is valid not because of extensive operator-norm bounds, but because of **quantum locality and linked-cluster expansion**:
1. External flux-free states $|\Psi_0\rangle$ have zero vortices.
2. A single spin flip $\sigma_j^\alpha$ is strictly local, creating exactly two adjacent visons.
3. In third order, $P_{\text{ff}} V R_Q(E_0) V R_Q(E_0) V P_{\text{ff}}$, the intermediate states can only return to the zero-flux sector if the three flipped bonds form a closed loop (elementary triangle of the honeycomb lattice).
4. Each localized intermediate state has a finite local defect energy denominator:
   $$E_{\text{intermediate}} - E_0 \ge \Delta_{\text{flux}} > 0.$$
5. Consequently, the expansion parameter is the **intensive, local ratio**:
   $$\lambda_{\text{local}} = \frac{h}{\Delta_{\text{flux}}} \ll 1,$$
   which remains strictly finite and small ($h/\Delta_{\text{flux}} \approx 0.16 \ll 1$ at $h=0.05 K$) as $N \to \infty$.

---

## 4. Track F4-02 Contract Repairs & Verified Finite-Torus Oracles (`W001-FND-02..05`)

The legacy `feshbach.py` / `exact_perturbation.py` helpers audited in `doc/audits/w001_foundation_review.md` are superseded for local testing by the contract-enforcing comparison oracles in `test/oracles/exact_pt_contracts.py` and `test/oracles/exact_pt_spin_oracles.py` (kept strictly outside production `src/kitaev_mf/` per `ADR-003`):

1. **Compressed Fixed-Projector Spectral Extraction (`W001-FND-03`):**
   `evaluate_compressed_feshbach_contract` validates finite self-adjoint inputs and nonnegative finite `pole_tol >= 0`, checks $P = P^\dagger = P^2$ and $[P, H_0] = 0$, constructs orthonormal bases $(V_P, V_Q)$ for $\operatorname{Ran}(P)$ and $\operatorname{Ran}(Q)$ via eigendecomposition of $P$, and diagonalizes $V_P^\dagger H_0 V_P$ and $V_Q^\dagger H_0 V_Q$ directly. Genuine zero sector eigenvalues are never discarded, guaranteeing exact energy-shift covariance $H_0 \mapsto H_0 + c I$, and $(P, Q)$ labels are never swapped when $E_Q^{\min} \le E_P^{\min}$. Joint flux-free projection $P_{\mathrm{ff}} = \prod_p \frac{I + W_p}{2}$ (`build_joint_flux_free_projector`) replaces single-$W_p$ proxies.
2. **Explicit Resolvent Validity Window $E \in \rho(Q H_0 Q|_{\operatorname{Ran} Q})$ (`D4` / `M0.7`):**
   Every call validates finite $E$ and nonnegative finite `pole_tol`, computes $\operatorname{dist}(E, \sigma(Q H_0 Q|_{\operatorname{Ran} Q}))$, raises `ResolventPoleError` on any pole crossing (in either $Q H_0 Q$ or perturbed $Q(H_0 + V)Q$), and distinguishes strictly-below-$Q$ windows ($E < E_Q^{\min}$, $\|R_Q(E)\| = (E_Q^{\min} - E)^{-1}$) from in-gap resolvent points ($E \in \rho(Q H_0 Q)$ with $E > E_Q^{\min}$).
3. **Exhaustive Small-Torus Certification vs. Sampled 2-Vison Upper Bounds (`M0.4`–`M0.6`, `W001-FND-03`):**
   Sampling only a single nearest-neighbor bond flip yields a **candidate upper bound** on $E_Q^{\min}$, not a certified full-$Q$ lower bound. Exhaustive enumeration over all $2^{L_1 L_2 - 1}$ flux patterns $\times$ 4 boundary twists (`enumerate_exhaustive_torus_flux_sectors`, classifying bond-adjacent displacements via shared edges and representing an empty separated class explicitly as `None`) proves:

   | Torus $(L_1, L_2)$ | $N$ | Global GS ($e_0$, $g_0$, sector) | $E_{P_{\mathrm{ff}}}^{\min}$ | True $E_{Q_{\mathrm{flux}}}^{\min}$ | True $\Delta_{\mathrm{flux}}$ | Adjacent 2-vison min | Separated 2-vison min |
   |---|---:|---|---:|---:|---:|---:|---:|
   | $(2, 2)$ | 8 | $-0.866025403784$, $g_0 = 1$ ($4$-vison $\pi$-flux) | $-6.4721359550$ | $-6.9282032303$ ($4$-vison) | **$-0.4560672753 < 0$** | $+0.6657121032$ | *empty* (`None`) |
   | $(2, 3)$ | 12 | $-0.816690225020$, $g_0 = 4$ ($1\times 0$-vison $+$ $3\times 4$-vison) | $-9.8002827002$ | $-9.8002827002$ ($4$-vison) | **$0.0000000000$** | $+0.5053286873$ | *empty* (`None`) |
   | $(3, 3)$ | 18 | $-0.793972367896$, $g_0 = 3$ (all in $P_{\mathrm{ff}}$) | $-14.2915026221$ | $-14.0746383760$ (sep. $2$-vison) | **$+0.2168642461 > 0$** | $+0.5730863600$ | **$+0.2168642461$** |

   On $(2,2)$, $(2,3)$, and $(3,2)$, every nonzero pair displacement shares a bond so no separated 2-vison class exists (`separated_pair_min_gap = None`). On $2 \times 2$, $E_{P_{\mathrm{ff}}}^{\min}$ lies in-gap in $\rho(Q_{\mathrm{flux}} H_K Q_{\mathrm{flux}})$ rather than below $E_Q^{\min}$. On $2 \times 3$, the accidental degeneracy between 1 zero-flux and 3 four-vison states gives $\Delta_{\mathrm{flux}} = 0$ and explains the exact split in `kitaev-numerics#31` between $\chi_{\mathrm{iso}}^{[111]} = 2.88576913$ and $\chi_{\mathrm{adiab}}^{[111]} = 3.45764764$ (eigenvalues $[2.69514296\ (\times 3),\; 3.45764764\ (\times 1)]$). On $3 \times 3$, the separated 2-vison gap ($+0.2169$) is $2.64\times$ below the adjacent-pair gap ($+0.5731$), and link plaquette ordering matches `torus_plaquettes` index-for-index (e.g., `(0,0,'z')` flips flattened indices `[0, 5]`).
4. **Negative-Semidefinite Second Order (`W001-FND-02`) & Zeeman Sign (`W001-FND-05`):**
   `build_standard_spin_zeeman_operator` implements exact $V = -\sum_i (h_x \sigma_i^x + h_y \sigma_i^y + h_z \sigma_i^z)$ with $V_y(\text{1-spin}, h_y=+1) = -\sigma_y$. For $E_0 < E_Q^{\min}$, $H_{\mathrm{eff}}^{(2)}(E_0) = P V Q (E_0 - Q H_0 Q)^{-1} Q V P \preceq 0$ is **negative semidefinite** with kernel $\ker(Q V P)$: $Q V P \neq 0$ guarantees a nonzero negative direction (even when $P V P = 0$), while strict negative definiteness requires injectivity of $Q V P$ on $\operatorname{Ran}(P)$ (illustrated by the rank-2 witness with spectrum `[-0.02, 0]`). Match against exact spin-ED static susceptibilities: $\chi^{[111]}(N=8, 12, 18) = 2.15470054,\; 2.88576913/3.45764764,\; 3.34303870$.
5. **Scope Boundary (`W001-FND-04` / `X-05`):**
   No bulk third-order chiral mass prefactor $C_{\mathrm{phys}}$ or thermodynamic linked-cluster convergence proof is claimed here; `t15` remains blocked on the full-$Q$ virtual-flux resolvent export from `kitaev-walk-geometry#16` (`X-05`).
