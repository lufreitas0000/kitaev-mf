# CONVENTIONS.md — 4-Majorana Gaussian `scMFT` (`kitaev-mf`)

**Status:** **Layer-A `conventions-v3.0` Adopted** (spin-$1/2$ Option 2 + Pairing 2B, superseding `conventions-v2.0`) with locked legacy `kitaev-mf` Python solver internals preserved behind exact unit-tested boundary adapters (PI Decision `D4`, zero solver breakage).
**Authoritative QSL Contract:** `research/qsl/contracts/qsl_conventions.json` (`schema_version: 3`, `conventions-v3.0`) · `research/qsl/docs/QSL_UNIFIED_NOTATION_SHEET.md` · `research/qsl/shared/qsl_macros.tex` · [`doc/notes/majorana_scmft_theory/majorana_scmft_theory.tex`](doc/notes/majorana_scmft_theory/majorana_scmft_theory.tex) (`v1.5`).

> **Rule for All Agents (Decision `D4`):** All prose, standalone technical notes, `KNOWLEDGE_MAP.md`, labbooks, manuscripts, and cross-repository export ports standardize on **`conventions-v3.0`** (canonical spin-$1/2$ Option 2 + Pairing 2B). Do **not** alter verified legacy Python solver internals (`(-c, b)` quartet, Pauli kernel, `constants.py`) or `HC-*.yaml` thresholds; convert strictly at module and export boundaries via [`src/kitaev_mf/domain/qsl_bridge.py`](src/kitaev_mf/domain/qsl_bridge.py). Read this file alongside [`doc/shared/NOTATION.md`](doc/shared/NOTATION.md).

---

## 1. Locked Legacy Internal `kitaev-mf` Python Conventions (Decision `D4`: Zero Breaking Changes)

| Quantity | Internal `kitaev-mf` Symbol / Code | Exact Definition |
| :--- | :--- | :--- |
| **Pauli & spin convention** | $\sigma_i^\alpha$ (`S_i^\alpha = \sigma_i^\alpha / 2`) | Eigenvalues $\pm 1$; pure FM Kitaev uses $K_{\mathrm{Pauli}} = -1.0$ in $H = +K_{\mathrm{Pauli}}\sum_{\langle ij\rangle_\alpha} \sigma_i^\alpha \sigma_j^\alpha - \frac{h}{\sqrt{3}}\sum_i(\sigma_i^x+\sigma_i^y+\sigma_i^z)$. |
| **Local Majorana basis** | $\mathbf{c}_i = (c_i^0, c_i^1, c_i^2, c_i^3)^T$ | Related to canonical `conventions-v3.0` $\gamma_i = (\gamma_i^0, \gamma_i^x, \gamma_i^y, \gamma_i^z)^T \equiv (+c_i, b_i^x, b_i^y, b_i^z)^T$ by the odd-parity involution $\mathbf{c}_i = P_0 \gamma_i = (-c_i, b_i^x, b_i^y, b_i^z)^T$ with $\{\,c_i^\mu, c_j^\nu\,\} = 2\delta_{ij}\delta^{\mu\nu}\mathbb{1}$. |
| **Local parity constraint** | $\mathcal{D}_i$ | $\mathcal{D}_i = +c_i^0 c_i^1 c_i^2 c_i^3 = +\gamma_i^x \gamma_i^y \gamma_i^z \gamma_i^0 = +b_i^x b_i^y b_i^z c_i = -(-1)^{n_{1,i}+n_{2,i}} = +1$ on the physical spin subspace $\mathcal{F}_{+,i}$. |
| **Legacy $\mathrm{SO}(4)$ matrices** | `G_MATRICES[a]`, `M_MATRICES[a]`, `N_MATRICES[a]` (`a in {1,2,3}`) | `constants.py`: $[M^a, M^b] = +2\epsilon_{abc}M^c$, $[G^a, G^b] = -2\epsilon_{abc}G^c$, $[M^a, G^b] = 0$, $N^a = \frac{1}{2}(M^a + G^a)$. |
| **Quadratic Hamiltonian & covariance** | $H = \frac{\mathrm{i}}{4}\mathbf{c}^T \mathbf{A} \mathbf{c}$, $\Omega_{ab} = \langle \mathrm{i} c_a c_b \rangle_{a\neq b}$ | Real skew-symmetric $\mathbf{A}^T = -\mathbf{A}$, $\Omega = \mathrm{i}\operatorname{sgn}(\mathrm{i}\mathbf{A})$, $\langle H \rangle = -\frac{1}{4}\operatorname{Tr}(\mathbf{A}\Omega)$. Bond matrix $U_b^{\mu\nu} = \langle \mathrm{i} c_i^\mu c_j^\nu \rangle$ ($i \in A \to j \in B$), on-site $V_s^{\mu\nu} = \langle \mathrm{i} c_s^\mu c_s^\nu \rangle$. |
| **Lagrange multiplier term** | `state.lambdas` ($\boldsymbol{\lambda}_s^{\mathrm{kmf}}$) | Enters on-site skew block as $B_s \supset +\sum_{a=1}^3 \lambda_s^{\mathrm{kmf},a} G^a$, i.e. $H_\lambda = +2\sum_{s,a} \lambda_s^{\mathrm{kmf},a} T_s^a$ where $T_s^a = \frac{\mathrm{i}}{8}\mathbf{c}_s^T G^a \mathbf{c}_s$. |
| **Energy normalization** | `EnergyBreakdown.per_site` | Intensive bulk energy strictly **per honeycomb site** $e = E / N_{\mathrm{sites}}$ ($N_{\mathrm{sites}} = 2 L^2$); localized vison energies extensive $V(R) = E_{2v}(R) - E_0$. Bloch phase $\mathrm{e}^{-\mathrm{i}\mathbf{k}\cdot\mathbf{R}}$. |
| **Directed bonds & plaquettes** | $b = (i \in A \to j \in B, \gamma_b)$, $W_p$ | Primitive $A \to B$ offsets: $z\,(0,0)$, $x\,(0,-1)$, $y\,(-1,0)$. Plaquette Wilson loop $W_p = \prod_{b \in \partial p} u_b$ (and 12-Majorana Pfaffian $\mathcal{W}_p = +\operatorname{Pf}(\Omega|_{\partial p})$). |

---

## 2. Canonical `conventions-v3.0` Layer-A Standard & Boundary Adapter (`src/kitaev_mf/domain/qsl_bridge.py`)

Across all six QSL repositories, Layer-A documentation and cross-repository ports use the spin-$1/2$ **Option 2 + Pairing 2B** formalism of `majorana_scmft_theory.tex` (`v1.5`, Appendix D.3) and `research/qsl/contracts/qsl_conventions.json` (`conventions-v3.0`), while [`qsl_bridge.py`](src/kitaev_mf/domain/qsl_bridge.py) (`QSLConventionBridgePort` / `DefaultQSLConventionBridge`) maps losslessly to `kitaev-mf`'s legacy `(-c, b)` Pauli kernel without altering Wave-1/Wave-2 solver internals (`HC-01..03`).

### 2.1 Canonical Spin-$1/2$ Option 2 + Pairing 2B Summary & $P_0$ Parity Involution

On the canonical `conventions-v3.0` quartet $\gamma_i = (\gamma_i^0, \gamma_i^x, \gamma_i^y, \gamma_i^z)^T \equiv (+c_i, b_i^x, b_i^y, b_i^z)^T = P_0 \mathbf{c}_i$ with $P_0 = \operatorname{diag}(-1, 1, 1, 1)$ (`P0_PARITY_BRIDGE`, $P_0^T = P_0 = P_0^{-1}$, $\det P_0 = -1$):

- **Microscopic spin-$1/2$ Hamiltonian:** $H = \frac{1}{2}\sum_{ij}\mathbf{S}_i^T \mathbf{J}_{ij}\mathbf{S}_j - \sum_i \mathbf{h}_i^T\mathbf{S}_i$ on $\mathcal{H}_{\mathrm{spin}} = (\mathbb{C}^2)^{\otimes N}$ with $S_i^a = \frac{1}{2}\sigma_i^a$, $[S_i^a, S_j^b] = \mathrm{i}\delta_{ij}\epsilon_{abc}S_i^c$, $\mathbf{S}_i^2 = \frac{3}{4}\mathbb{1}$. Converting to Pauli form $H = \frac{1}{2}\sum_{ij}\bm{\sigma}_i^T \mathbf{J}_{ij}^{\mathrm{Pauli}}\bm{\sigma}_j - \sum_i (\mathbf{h}_i^{\mathrm{Pauli}})^T\bm{\sigma}_i$ obeys **$\mathbf{J}_{ij} = 4\mathbf{J}_{ij}^{\mathrm{Pauli}}$** (FM Kitaev $K = -4 \leftrightarrow K_{\mathrm{Pauli}} = -1$) and **$\mathbf{h}_i = 2\mathbf{h}_i^{\mathrm{Pauli}}$**. Pure Kitaev ground-state energy per site: $E_0/N = -\frac{|K|}{8}W_3(1) = -\frac{|K_{\mathrm{Pauli}}|}{2}W_3(1) \approx -0.78729901\,|K_{\mathrm{Pauli}}|$.
- **Orthonormal $\mathfrak{so}(4)$ ideals (`SO4_L`, `SO4_R`, Cartesian keys $a \in \{x,y,z\}$ strictly — numeric keys forbidden):** under $\langle\mathsf{A},\mathsf{B}\rangle = \operatorname{Tr}(\mathsf{A}^T\mathsf{B})$ (no subscript $F$) and Hodge star $(\star\mathsf{A})_{\mu\nu} = \frac{1}{2}\epsilon_{\mu\nu\rho\sigma}\mathsf{A}_{\rho\sigma}$ ($\epsilon_{0xyz} = +1$), $\star\mathsf{L}^a = +\mathsf{L}^a$ (self-dual physical spin ideal) and $\star\mathsf{R}^a = -\mathsf{R}^a$ (anti-self-dual parton gauge ideal):
  $$(\mathsf{L}^a)_{0,a} = -\frac{1}{2},\quad (\mathsf{L}^a)_{a,0} = +\frac{1}{2},\quad (\mathsf{L}^a)_{b,c} = -\frac{1}{2}\epsilon_{abc},$$
  $$(\mathsf{R}^a)_{0,a} = +\frac{1}{2},\quad (\mathsf{R}^a)_{a,0} = -\frac{1}{2},\quad (\mathsf{R}^a)_{b,c} = -\frac{1}{2}\epsilon_{abc},$$
  satisfying $[\mathsf{L}^a, \mathsf{L}^b] = +\epsilon_{abc}\mathsf{L}^c$, $[\mathsf{R}^a, \mathsf{R}^b] = +\epsilon_{abc}\mathsf{R}^c$, $[\mathsf{L}^a, \mathsf{R}^b] = 0$, $(2\mathsf{L}^a)^2 = (2\mathsf{R}^a)^2 = -\mathbb{1}_4$.
- **Quantization functor & AQFT constrained kinematics:** $\hat{\mathcal{O}}_i(\mathsf{A}) = \frac{\mathrm{i}}{4}\gamma_i^T\mathsf{A}\gamma_i$ obeys $D_i\hat{\mathcal{O}}_i(\mathsf{A}) = +\hat{\mathcal{O}}_i(\star\mathsf{A})$, giving the local single-site embedding $\hat{L}_i^a = \hat{\mathcal{O}}_i(\mathsf{L}^a) = P_{+,i}(\frac{\mathrm{i}}{2}\gamma_i^a\gamma_i^0) = \pi_{+,i}(S_i^a)$ and $\hat{R}_i^a = \hat{\mathcal{O}}_i(\mathsf{R}^a) = -P_{-,i}(\frac{\mathrm{i}}{2}\gamma_i^a\gamma_i^0) \in \mathcal{I}_{\mathrm{unphys}} = \ker\mathcal{C}_\iota$. On an $N$-site lattice with spectator sites ($N \ge 2$), the global non-unital corner embedding carries spectator physical projectors, $\pi_+(S_i^a) = \iota S_i^a \iota^\dagger = P_G \hat{L}_i^a P_G = \hat{L}_i^a \prod_{k\neq i} P_{+,k}$ (agreeing with $\hat{L}_i^a$ after physical compression $\mathcal{C}_\iota$, not on the enlarged lattice Fock space). Main prose fixes Kitaev's single-pair lift $\hat{L}_i^a - \hat{R}_i^a = \hat{\mathcal{O}}_i(\mathsf{L}^a - \mathsf{R}^a) = \frac{\mathrm{i}}{2}\gamma_i^a\gamma_i^0$ ($\mathcal{C}_\iota(\hat{L}_i^a - \hat{R}_i^a) = S_i^a$).
- **Exact Left $\leftrightarrow$ Right Swap & Legacy Matrix Adapter (`kitaev-mf` Python $\leftrightarrow$ `conventions-v3.0`):**

| Object | Legacy `kitaev-mf` Python (`(-c, b)`, Pauli) | Exact Adapter to `conventions-v3.0` (Spin-$1/2$, `(+c, b)`) |
| :--- | :--- | :--- |
| **Majorana quartet** | $\mathbf{c}_i = (-c_i, b_i^x, b_i^y, b_i^z)^T$ | $\gamma_i = P_0 \mathbf{c}_i = (+c_i, b_i^x, b_i^y, b_i^z)^T$, $P_0 = \operatorname{diag}(-1,1,1,1)$ |
| **$\mathfrak{so}(4)$ generators** | `M_MATRICES[a]`, `G_MATRICES[a]`, `N_MATRICES[a]` | $P_0\mathsf{L}^a P_0 = \mathsf{R}^a$, $P_0\mathsf{R}^a P_0 = \mathsf{L}^a$; $+\frac{1}{2}M^a = \mathsf{R}^a$ (spin in `(-c, b)`), $-\frac{1}{2}G^a = \mathsf{L}^a$ (gauge in `(-c, b)`), $N^a = \mathsf{R}^a - \mathsf{L}^a$, $P_0 N^a P_0 = \mathsf{L}^a - \mathsf{R}^a$ |
| **Quantized spin & gauge** | $S_i^a = \frac{\mathrm{i}}{4}\mathbf{c}_i^T \mathsf{R}^a \mathbf{c}_i$, $T_i^a = \frac{\mathrm{i}}{8}\mathbf{c}_i^T G^a \mathbf{c}_i$ | $\hat{L}_i^a = \frac{\mathrm{i}}{4}\gamma_i^T\mathsf{L}^a\gamma_i = \pi_{+,i}(S_i^a)$ ($\pi_+(S_i^a) = \hat{L}_i^a \prod_{k\neq i} P_{+,k}$ globally); $\hat{R}_i^a = \frac{\mathrm{i}}{4}\gamma_i^T\mathsf{R}^a\gamma_i = -T_i^a$ ($= G_i^{\mathrm{v2},a}$); $\sigma_i^a = \mathrm{i}b_i^a c_i = \mathrm{i}c_i^0 c_i^a = 2(\hat{L}_i^a - \hat{R}_i^a)$ |
| **Lagrange multipliers** | $\boldsymbol{\lambda}_i^{\mathrm{kmf}}$ in $+2\boldsymbol{\lambda}_i^{\mathrm{kmf}}\cdot\mathbf{T}_i$ | **$\boldsymbol{\lambda}_i^{\mathrm{v3}} = \boldsymbol{\lambda}_i^{\mathrm{v2}} = -2\,\boldsymbol{\lambda}_i^{\mathrm{kmf}}$** in $+\boldsymbol{\lambda}_i^{\mathrm{v3}}\cdot\hat{\mathbf{R}}_i$ (`lambdas_kmf_to_v2` / `_v2_to_kmf`) |
| **Gauge cochains & Pfaffian** | $\mathsf{V}_i^{\mathrm{kmf}}, \mathsf{U}_{ij}^{\mathrm{kmf}}, \Omega^{\mathrm{kmf}}$ | $\mathsf{V}_i^{\mathrm{v3}} = P_0 \mathsf{V}_i^{\mathrm{kmf}} P_0$, $\mathsf{U}_{ij}^{\mathrm{v3}} = P_0 \mathsf{U}_{ij}^{\mathrm{kmf}} P_0$; $\operatorname{Pf}(P_0^{\oplus N} A P_0^{\oplus N}) = (-1)^N \operatorname{Pf}(A)$ ($\langle D_i\rangle_G = +\operatorname{Pf}(\mathsf{V}_i^{\mathrm{v3}}) = -\operatorname{Pf}(\mathsf{V}_i^{\mathrm{kmf}})$) |
| **Couplings & Zeeman** | Pauli $+K_{\mathrm{Pauli}}$ (`-1.0` FM), $\mathbf{h}^{\mathrm{Pauli}}$ | $\mathbf{J}_{ij} = 4\mathbf{J}_{ij}^{\mathrm{Pauli}}$ (`K = -4.0` FM), $\mathbf{h}_i = 2\mathbf{h}_i^{\mathrm{Pauli}}$ |

### 2.2 Exclusive Symbols: $W_p$ and Pure-Kitaev $(u_{ij}^c, v_{ij})$

- **Pure-Kitaev directed bond scalars ($i \in A \to j \in B$):**
  $$u_{ij}^c \equiv \mathsf{U}_{ij}^{cc} = \langle \mathrm{i} \gamma_i^c \gamma_j^c \rangle = \langle \mathrm{i} b_i^c b_j^c \rangle, \qquad v_{ij} \equiv \mathsf{U}_{ij}^{00} = \langle \mathrm{i} \gamma_i^0 \gamma_j^0 \rangle = \langle \mathrm{i} c_i c_j \rangle$$
  (invariant under $P_0$; at pure FM Kitaev $u = +1$, $v \approx -0.5248657458506$ identically in both `kitaev-mf` and `ksl-sc-bilayer`).
- **Plaquette Wilson loop ($W_p$, reserved exclusively for Kitaev plaquettes):**
  On the physical 6-site hexagon subspace ($D_i = +1$), the three $A \to B$ and three $B \to A$ perimeter steps yield $(-\mathrm{i})^3(+\mathrm{i})^3 = +1$, giving the exact projected operator identity (verified on the $2^{12} = 4096$-state sparse Fock space):
  $$P_{\mathrm{phys}}\, W_p^{\mathrm{spin}}\, P_{\mathrm{phys}} = P_{\mathrm{phys}}\left(+\prod_{b \in \partial p} \mathrm{i} \gamma_{A_b}^{c_b} \gamma_{B_b}^{c_b}\right) P_{\mathrm{phys}}, \qquad \mathcal{W}_p(\Omega) = +\operatorname{Pf}(\Omega|_{\partial p}), \qquad W_p^{\mathrm{MF}} = \prod_{b \in \partial p} u_b.$$

### 2.3 Cross-QSL Coupling & Unified Chiral $\kappa$ Port Conversions

Under the canonical chiral three-spin Hamiltonian $H_\kappa = -\kappa_{\mathrm{spin}}\sum_{\langle ijk\rangle} S_i^x S_j^y S_k^z = -\kappa_{\mathrm{Pauli}}\sum_{\langle ijk\rangle} \sigma_i^x \sigma_j^y \sigma_k^z$ (summed over all $3N$ oriented honeycomb corners; 6 wedges per plaquette), $|d_z(\mathbf{k})| = \frac{1}{2}|\kappa_{\mathrm{spin}}||g_H(\mathbf{k})| = 4|\kappa_{\mathrm{Pauli}}||g_H(\mathbf{k})| = 2|\kappa_{\mathrm{KWG}}||g_H(\mathbf{k})|$ with $|g_H(\mathbf{K})| = \frac{3\sqrt{3}}{2}$:

| Source $\leftrightarrow$ Target | Exact Port Equation (`conventions-v3.0`) | Function in `qsl_bridge.py` |
| :--- | :--- | :--- |
| Canonical spin-$1/2$ $\leftrightarrow$ `kitaev-mf` Pauli | $K = 4 K_{\mathrm{Pauli}}$ (`-4.0 <-> -1.0` FM), $\mathbf{h} = 2\mathbf{h}^{\mathrm{Pauli}}$; $\kappa_{\mathrm{static}} = \kappa_{\mathrm{Pauli}} = \frac{1}{8}\kappa_{\mathrm{spin}}$ | Boundary scaling (Decision `D4`) |
| `kitaev-mf` / `kitaev-numerics` $\leftrightarrow$ `ksl-sc-bilayer` | $K_{\mathrm{Pauli}} = -K_{\mathrm{bilayer}}$ (`-1.0 <-> +1.0` FM; $K = -4 K_{\mathrm{bilayer}}$) | `kitaev_coupling_pauli_to_bilayer` / `_bilayer_to_pauli` |
| `kitaev-walk-geometry` $\leftrightarrow$ `kitaev-mf` | $\kappa_{\mathrm{static}} = \frac{1}{2}\kappa_{\mathrm{KWG}}$; single-particle edge $\Delta_{\mathrm{sp}} = 6\sqrt{3}|\kappa_{\mathrm{static}}| = 3\sqrt{3}|\kappa_{\mathrm{KWG}}|$; full particle–hole gap $\Delta_K = \Delta_{\mathrm{can}}^{\mathrm{MF}} = 4\Delta_K^{\mathrm{MF}} = 12\sqrt{3}|\kappa_{\mathrm{static}}| = 6\sqrt{3}|\kappa_{\mathrm{KWG}}| = \Delta_K^{\mathrm{KWG}}$ | `chiral_kappa_kwg_to_kmf_static` / `_kmf_static_to_kwg` |
| `kitaev-mf` $\leftrightarrow$ `ksl-sc-bilayer` / `kitaev-coherent-spectroscopy` | $\kappa_{\mathrm{KSLSC}} = \kappa_{\mathrm{KCS}} = \kappa_{\mathrm{static}} = \kappa_{\mathrm{Pauli}} = \frac{1}{2}\kappa_{\mathrm{KWG}} = \frac{1}{8}\kappa_{\mathrm{spin}}$ ($\Delta_{\mathrm{KSL}} = \Delta_{\mathrm{sp}} = \frac{1}{2}\Delta_K$; never conflate spectral $\kappa_{\mathrm{KSLSC}} = \kappa_{\mathrm{KWG}}/2$ with perturbative field scaling $\kappa_{\mathrm{KSLSC}}(\mathbf{h}) = \kappa_{\mathrm{KWG}}(\mathbf{h})/6$ as $h \to 0$) | `chiral_kappa_kmf_static_to_kslsc` / `chiral_full_gap_canonical` |

---

## 3. Governance Decisions & Status Notes

- **Resolved (`D4`, `lufreitas0000/kitaev-mf#25`):** Under `⭐ PI` Decision `D4`, Layer-A documentation, technical notes (`majorana_scmft_theory.tex` `v1.5`, Appendix D.3), and export ports adopt `conventions-v3.0`, while verified `kitaev-mf` Python solver internals permanently retain `(-c, b)` + Pauli normalization behind the unit-tested `qsl_bridge.py` (`P_0`) boundary adapter.
- **Hypothesis Thresholds (`HC-01..03`):** Pre-registered numerical `support_if` / `refute_if` thresholds in `doc/hypotheses/HC-01.yaml`–`HC-03.yaml` were ratified in `v1.2` (`KMF-1..3`, 2026-12-02).
