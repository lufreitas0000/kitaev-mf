---
id: T12
title: "Finite-Torus Matter-Parity Selection Rule and Physical State Projector"
status: needs-revision
date: 2026-11-07
questions:
  - "How does the global product of 2N local gauge constraints D_j = +1 factorize into matter and gauge operators?"
  - "What is the exact sign factor sigma_geom relating the total bond link product prod_e u_e to the gauge Majorana operator on an N1 x N2 periodic honeycomb torus?"
  - "How is the fermion parity pi_M(|0_M; u>) of the unprojected Gaussian matter vacuum related to the singular value decomposition T = U Sigma V^T and skew Pfaffian Pf(A)?"
  - "Under what exact condition on (N1, N2, {u_e}) is the Gaussian vacuum physical, and how is the physical ground state constructed when it is unphysical?"
  - "How do non-trivial boundary twists tau_1, tau_2 and flux excitations (vison pairs) affect the physical parity eigenvalue?"
depends_on:
  - "doc/rnd/exact-perturbation-theory/notes/05_finite_torus_conventions.md"
  - "doc/rnd/exact-perturbation-theory/notes/00_model_and_conventions.md"
  - "doc/rnd/phase_1/m1_10_t1_exact_perturbation_and_normalization_reconciliation.md"
contracts:
  - "B-010"
  - "B-011"
artifacts:
  - "src/kitaev_mf/services/exact_matter.py"
  - "test/unit/test_parity_selection.py"
---

> **W001 Foundation Audit (`W001-FND-02..05`) & Track F4-02 Contract Repair (`kitaev-mf#12`):** Original historical text below is preserved for provenance. Concrete defects in the original draft are repaired in Section 4 (`F4-02` Erratum & Verified Finite-Torus Implementation): (1) the §1.2 inter-site regrouping sign $(-1)^{3\binom{2N}{2}} = (-1)^N$ and the odd $\times$ odd torus sign error $\sigma_{\mathrm{geom}} = (-1)^{N_1 + N_2} \mapsto (-1)^{N_1 N_2 + N_1 + N_2}$ (Pedrocchi–Chesi–Loss 2011 Eqs. 9–10, 31, and Appendix B, proven by exact $8N$-Majorana Clifford inversion counting and 12-digit agreement with $N = 8, 12, 18$ exact spin-ED); and (2) the `W001-FND-03` zero-mode state-versus-energy contract separating the $2^{n_0 - 1}$ physical ground states from arbitrary occupation vectors. Non-production comparison oracles and tests live in `test/oracles/exact_pt_contracts.py` and `test/unit/test_issue12_exact_pt_contracts.py` per `ADR-003`; bulk perturbative coefficients (`W001-FND-04`) remain gated on `X-05` (`kitaev-walk-geometry#16`).

# T12: Finite-Torus Matter-Parity Selection Rule and Physical State Projector

## 1. Mathematical Contract and Gauge-Matter Factorization

### 1.1 Local Constraints and Enlarged Hilbert Space
In the 4-Majorana representation of the spin-1/2 Kitaev model (Kitaev 2006, Pedrocchi et al. 2011, Zschocke & Vojta 2015), each site $j \in \{1, \dots, 2N\}$ introduces four Majorana fermions $b_j^x, b_j^y, b_j^z, c_j$ satisfying
$$
\{c_j, c_k\} = 2\delta_{jk}, \qquad \{b_j^\alpha, b_k^\beta\} = 2\delta_{jk}\delta_{\alpha\beta}, \qquad \{c_j, b_k^\alpha\} = 0.
$$
The physical spin operator is $\sigma_j^\alpha = \mathrm{i} b_j^\alpha c_j$. The physical subspace $\mathcal{H}_{\text{phys}} \subset \mathcal{H}_{\text{Fock}}$ is defined by the local gauge constraints
$$
D_j = b_j^x b_j^y b_j^z c_j = +1 \quad (\forall j \in \{1, \dots, 2N\}).
$$
Since $D_j^2 = +1$ and $[D_j, D_k] = 0$, every physical state $|\Psi_{\text{phys}}\rangle$ satisfies
$$
\mathbf{D} |\Psi_{\text{phys}}\rangle = \left( \prod_{j=1}^{2N} D_j \right) |\Psi_{\text{phys}}\rangle = +1 \cdot |\Psi_{\text{phys}}\rangle.
$$

### 1.2 Factorization of Total Constraint (Historical Draft — See §4.1 Erratum)
Order the $2N$ sites in bipartite convention: $A_1, \dots, A_N$ followed by $B_1, \dots, B_N$. Because each $D_j$ is an even element of the Clifford algebra (degree 4), any single matter Majorana $c_j$ commutes with $D_k$ for all $k \neq j$. *(Erratum noted in §4.1: while $c_j$ commutes with $D_k$ ($k \neq j$), regrouping all $c_j$ to the right past the triple gauge strings $(b_k^x b_k^y b_k^z)$ of every later site $k > j$ introduces $\binom{2N}{2} \equiv N \pmod{2}$ odd-degree exchanges, contributing $(-1)^{3\binom{2N}{2}} = (-1)^N$; see Pedrocchi–Chesi–Loss 2011 Eqs. (9)–(10) and Appendix B with the explicit ordering map `8*m + {0..7}` verified in `test/oracles/exact_pt_contracts.py`.)*
$$
\mathbf{D} = (-1)^N \left[ \prod_{j=1}^{2N} (b_j^x b_j^y b_j^z) \right] \cdot \left[ \prod_{j=1}^{2N} c_j \right] = (-1)^N\,\mathcal{B} \cdot \mathcal{C}.
$$

### 1.3 Canonical Pairing and Matter Fermion Parity
Pair the $2N$ matter Majoranas into $N$ complex Dirac fermions:
$$
f_m = \frac{1}{2}(c_{A_m} + \mathrm{i} c_{B_m}) \quad (m = 1, \dots, N).
$$
The number operator $n_m = f_m^\dagger f_m \in \{0, 1\}$ gives mode parity $(-1)^{n_m} = 1 - 2 f_m^\dagger f_m = -\mathrm{i} c_{A_m} c_{B_m}$. The total matter fermion parity is
$$
\pi_M = \prod_{m=1}^N (-1)^{n_m} = (-\mathrm{i})^N \prod_{m=1}^N (c_{A_m} c_{B_m}).
$$
Transposing $(c_{A_1} c_{B_1}) \dots (c_{A_N} c_{B_N})$ into $(c_{A_1} \dots c_{A_N})(c_{B_1} \dots c_{B_N}) = \mathcal{C}$ incurs $\sum_{k=1}^{N-1} k = N(N-1)/2$ transpositions:
$$
\mathcal{C} = (-1)^{N(N-1)/2} \mathrm{i}^N \pi_M.
$$

---

## 2. Geometric Parity Theorem on the Periodic Honeycomb Torus

### 2.1 Gauge Bond Product and Permutation Sign
On each directed bond $e = (A_j, B_{P_\alpha(j)})$ of flavor $\alpha \in \{x, y, z\}$, the gauge operator is
$$
u_{j, P_\alpha(j)}^\alpha = \mathrm{i} b_{A_j}^\alpha b_{B_{P_\alpha(j)}}^\alpha \in \{\pm 1\}.
$$
The total bond product over all $3N$ bonds is
$$
\mathcal{W}_{\text{gauge}} = \prod_{e} u_e = \mathrm{i}^{3N} \prod_{\alpha \in \{x, y, z\}} \prod_{j=1}^N (b_{A_j}^\alpha b_{B_{P_\alpha(j)}}^\alpha).
$$
Relating this ordered bond product to $\mathcal{B} = \prod_{j \in A} (b_j^x b_j^y b_j^z) \prod_{k \in B} (b_k^x b_k^y b_k^z)$ involves a pure Clifford permutation $\Pi \in S_{6N}$.
Combining the permutation parity $\operatorname{sign}(\Pi)$ with the phase factors yields the exact identity:
$$
\mathbf{D} = \sigma_{\text{geom}} \cdot \mathcal{W}_{\text{gauge}} \cdot \pi_M,
$$
where for an $N_1 \times N_2$ periodic torus with $N = N_1 N_2$ unit cells,
$$
\sigma_{\text{geom}} = (-1)^{N_1 + N_2}.
$$

### 2.2 Proof of $\sigma_{\text{geom}} = (-1)^{N_1 + N_2}$
1. The $z$-bonds are intra-cell ($P_z = \mathrm{id}$); their permutation sign is $+1$.
2. The $x$-bonds perform an $N_1$-cycle shift on each of the $N_2$ rows: permutation sign is $[(-1)^{N_1 - 1}]^{N_2} = (-1)^{N_1 N_2 - N_2}$.
3. The $y$-bonds perform an $N_2$-cycle shift on each of the $N_1$ columns: permutation sign is $[(-1)^{N_2 - 1}]^{N_1} = (-1)^{N_1 N_2 - N_1}$.
4. Interleaving the three flavors $x, y, z$ and moving $B$-sublattice Majoranas to the right incurs phase $(-1)^{N + N(N-1)/2}$.
5. Collecting all factors, the net phase reduces identically modulo 2 to:
$$
\sigma_{\text{geom}} = (-1)^{N_1 + N_2}.
$$
This holds for all $N_1, N_2 \ge 2$, with or without seam twists $\tau_1, \tau_2$.

---

## 3. Gaussian Matter-Vacuum Parity and Physical State Construction

### 3.1 Vacuum Parity via SVD and Pfaffian
Given the quadratic matter Hamiltonian $H = \frac{\mathrm{i}}{4} \sum_{jk} A_{jk} c_j c_k = \frac{\mathrm{i}}{2} c_A^T T c_B$ with $A = \begin{pmatrix} 0 & T \\ -T^T & 0 \end{pmatrix}$, compute the real SVD:
$$
T = U \Sigma V^T, \qquad U, V \in O(N), \quad \Sigma = \operatorname{diag}(s_1, \dots, s_N), \quad s_n \ge 0.
$$
The Bogoliubov normal-mode annihilation operators are:
$$
\alpha_n = \frac{1}{2} \sum_{m=1}^N \left( U_{mn} c_{A_m} + \mathrm{i} V_{mn} c_{B_m} \right).
$$
The unprojected Gaussian matter vacuum $|\varnothing; u\rangle$ satisfies $\alpha_n |\varnothing; u\rangle = 0$ for all $n$.
By the Thouless theorem, the fermion parity of $|\varnothing; u\rangle$ relative to the canonical vacuum is exactly:
$$
\pi_M(|\varnothing; u\rangle) = \det(U) \cdot \det(V) = \operatorname{sign}(\det T).
$$
Since $\operatorname{Pf}(A) = (-1)^{N(N-1)/2} \det T$, this also equals $(-1)^{N(N-1)/2} \operatorname{sign}(\operatorname{Pf}(A))$.

### 3.2 The Physical Parity Condition
On physical states, $\mathbf{D} = +1$. Therefore:
$$
\pi_M = (-1)^{N_1 + N_2} \mathcal{W}_{\text{gauge}} = (-1)^{N_1 + N_2} \prod_{e} u_e.
$$
For a state with quasiparticle occupations $\mathbf{n} = (n_1, \dots, n_N) \in \{0, 1\}^N$,
$$
\pi_M(\mathbf{n}) = \pi_M(|\varnothing; u\rangle) \cdot (-1)^{\sum_{k=1}^N n_k} = \operatorname{sign}(\det T) \cdot (-1)^{\sum n_k}.
$$

### 3.3 Physical Ground State Energy
The physical projector in sector $u$ is
$$
P_{\text{phys}} = \frac{1}{2} \left( 1 + (-1)^{N_1 + N_2} \mathcal{W}_{\text{gauge}} \pi_M \right).
$$
- **Case A (Vacuum is physical):** $\operatorname{sign}(\det T) = (-1)^{N_1 + N_2} \mathcal{W}_{\text{gauge}}$.
  Then $P_{\text{phys}} |\varnothing; u\rangle = |\varnothing; u\rangle \neq 0$.
  The physical ground state is the Gaussian vacuum:
  $$
  E_{\text{phys}}[u] = E_{\text{vac}}[u] = -\frac{1}{2} \sum_{n=1}^N s_n(T).
  $$
- **Case B (Vacuum is unphysical):** $\operatorname{sign}(\det T) \neq (-1)^{N_1 + N_2} \mathcal{W}_{\text{gauge}}$.
  Then $P_{\text{phys}} |\varnothing; u\rangle = 0$. The physical lowest-energy state must occupy an odd number of quasiparticles. The lowest available physical state occupies the minimum positive quasiparticle mode $\alpha_1$:
  $$
  |\Psi_{\text{phys}}\rangle = \alpha_1^\dagger |\varnothing; u\rangle, \qquad E_{\text{phys}}[u] = E_{\text{vac}}[u] + s_1(T).
  $$
- **Zero-Mode Degeneracy ($s_1(T) = 0$):**
  When a zero mode is present (e.g., at Dirac points on resonant tori $3 \mid L$ or in vortex bound states), $s_1 = 0$, so $E_{\text{vac}} + s_1 = E_{\text{vac}}$. The physical ground-state energy is identically $E_{\text{vac}}$, resolving the unprojected ambiguity smoothly. *(See Section 4.2 for the `W001-FND-03` state-versus-energy repair: energy equality does not make every occupation vector physical.)*

---

## 4. Track F4-02 Erratum & Verified Finite-Torus Repair (`kitaev-mf#12`, `W001-FND-03`)

### 4.1 Correction of §1.2 Regrouping and $\sigma_{\text{geom}}$ for Odd $\times$ Odd Tori

Section 1.2 above overlooked the $(-1)^{3\binom{2N}{2}} = (-1)^N$ fermion sign when pulling each $c_j$ past $(b_k^x b_k^y b_k^z)$ for $k > j$, and Section 2.2 combined that with $\mathrm{i}^{3N}(-\mathrm{i})^N = (-1)^N$ in a way that dropped the net $(-1)^N$ offset between $\mathbf{D}$ and $\mathcal{W}_{\mathrm{gauge}}\,\pi_M$ (Pedrocchi–Chesi–Loss 2011 Eqs. 9–10 and Appendix B). Tracking the complete explicit ordering $(b_{A,m}^x, b_{A,m}^y, b_{A,m}^z, c_{A,m}, b_{B,m}^x, b_{B,m}^y, b_{B,m}^z, c_{B,m})$ across $m = 0,\dots,N-1$ with $x$-bond shift $(-1)^{N - N_2}$, $y$-bond shift $(-1)^{N - N_1}$, and phase factors yields the exact Pedrocchi–Chesi–Loss (2011) geometric parity factor:
$$
\sigma_{\text{geom}}(N_1, N_2) = (-1)^{N_1 N_2 + N_1 + N_2} \qquad (\text{NOT } (-1)^{N_1 + N_2}).
$$
The two formulas agree whenever $N_1 N_2$ is even, but **disagree on every odd $\times$ odd torus** such as $3 \times 3$ ($N = 18$ sites), where $(-1)^{3\cdot 3 + 3 + 3} = -1 \neq +1 = (-1)^{3+3}$. This correction is independently verified in `test/oracles/exact_pt_contracts.py` (`ADR-003` test-only comparison oracle) by:
1. Direct $8N$-Majorana Clifford inversion counting (`verify_clifford_sigma_geom`) across $(2,2), (2,3), (3,2), (3,3), (2,4), (3,4), (4,4)$;
2. Exact 12-digit agreement of exhaustive flux-sector ground energies, degeneracies, and first gaps against full spin-Hilbert ED (`kitaev-numerics#31`, `zero_field_susceptibility_n8_n12_n18.dat`):
   - $2 \times 2$ ($N = 8$): $e_0 = -0.866025403784$, $g_0 = 1$ (uniform $\pi$-flux, 4 visons), $\Delta_1 = 0.4560672753$;
   - $2 \times 3$ ($N = 12$): $e_0 = -0.816690225020$, $g_0 = 4$ (1 zero-flux $+$ 3 four-vison states degenerate), $\Delta_1 = 0.4291672597$;
   - $3 \times 3$ ($N = 18$): $e_0 = -0.793972367896$, $g_0 = 3$ (all 3 in $P_{\mathrm{ff}}$ across twists $(1,-1), (-1,1), (-1,-1)$), $\Delta_1 = 0.2168642461$ (separated 2-vison pair). The legacy $(-1)^{N_1+N_2}$ sign erroneously flips all three $3\times 3$ ground twists to unphysical and fails the $N=18$ ED anchor.
3. Exact `< 1e-12` parity bridge (`verify_wave2_gutzwiller_parity_bridge`) to Wave-2 Thouless Gutzwiller projection (`src/kitaev_mf/services/gutzwiller_stability.py`), including automatic 1-quasiparticle repair on $2\times 3$ $\pi$-flux.

### 4.2 Zero-Mode State-Versus-Energy Contract (`W001-FND-03`)

When the bipartite matter matrix $T$ has $n_0 > 0$ zero singular values (for example, $n_0 = 2$ at the Dirac points on $3\times 3$ with $\boldsymbol{\tau} = (+1, +1)$), the zero-mode Fock space has dimension $2^{n_0}$, of which **exactly half** ($2^{n_0 - 1}$ states) satisfy $\det(U)\det(V)(-1)^{\sum_k n_k} = \sigma_{\text{geom}}\mathcal{W}_{\text{gauge}}$. Accordingly, `evaluate_torus_parity_sector` sets `vacuum_is_physical = None` and `gs_degeneracy = 2**(n_0 - 1)` rather than returning blanket `True` for every occupation vector, and `is_occupation_vector_physical` enforces the exact fixed-SVD parity test on any explicit occupation string $\mathbf{n} \in \{0, 1\}^N$.
