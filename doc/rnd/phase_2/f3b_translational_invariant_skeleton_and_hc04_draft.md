# Track F3B-01: Analytical Translational-Invariant Phase-Diagram Skeleton & `HC-04` Pre-Registration Candidate Draft

**Status:** Pre-registration analytical skeleton and candidate threshold proposal for `⭐ PI` review (**not** a locked `doc/hypotheses/HC-04.yaml` contract).

**Branch / Lineage:** `feat/f3-projection-gate-and-phase-skeleton` (incorporates `main` @ `b78181f` and targets `main`).
**Companion Code & Tests:**
- [projection_oracles.py](../../../src/kitaev_mf/services/projection_oracles.py), [zeeman_and_pav_oracles.py](../../../src/kitaev_mf/services/zeeman_and_pav_oracles.py), [gutzwiller_diagnostics.py](../../../src/kitaev_mf/services/gutzwiller_diagnostics.py) (`F3A-02`, `#27 F0–F2` & `#29 A05`)
- [phase_stability.py](../../../src/kitaev_mf/services/phase_stability.py) (`F3B-01`)
- [test_issue27_projection_and_zeeman_a05.py](../../../test/unit/test_issue27_projection_and_zeeman_a05.py) & [test_phase_stability_klein_and_rpa.py](../../../test/unit/test_phase_stability_klein_and_rpa.py)

---

## 1. Plain-Language Conclusion & Why It Matters

Before launching dense multi-cell sweeps of the extended Kitaev magnet $J\text{--}K\text{--}\Gamma\text{--}\Gamma'\text{--}\mathbf{h}$, we have established an **exact analytical and linear-response skeleton** that tells us *in advance* which symmetries constrain the phase diagram, where the uniform polarized mean-field state loses gauge stability, which ordering wavevectors destabilize the 2-site spin liquid, and which minimal magnetic unit cells are mandatory in each parameter sector.

Equally important, our companion `#27 F0–F2` projection gate demonstrates concretely why **unprojected $\eta = -1$ energies alone cannot rank competing phases away from the pure Kitaev point**: on an $N = 8$ ($2\times 2$) torus at $K = -1$ and $h_{[111]} = 0.38$, both the QSL and polarized branches converge cleanly with strictly positive physical weights, yet unprojected $\eta = -1$ selects the polarized branch ($-0.8800 < -0.8656$) while exact Gutzwiller projection selects the QSL by $-0.1179$ per site ($-0.9979 < -0.8800$). On the ferromagnetic Heisenberg dimer ($N = 2$ odd parity and $N = 4$ two-copy even parity), an unprojected $\eta = -1$ Gaussian state with vanishing gauge first moments dips below the exact physical ground energy ($-3J < -J$ and $-6J < -2J$) solely because its global physical weight is identically zero ($w = 0$). Any multi-cell `HC-04` phase-diagram contract must therefore couple **exact symmetry + RPA unit-cell selection** with a mandatory **positive-weight ($w > 10^{-14}$) physical projection gate**.

---

## 2. Epistemic Classification of Results

| Result | Epistemic Status | Verification Anchor |
|---|---|---|
| Local leakage identity $\ell_j = \frac{1}{2} - 2\|\mathbf{m}_j\|_2^2 + 2\|\mathbf{q}_j\|_2^2$ and $50\%$ gauge-neutral bound | **Proved exact identity** (Gaussian states) | `< 1e-14` vs exact $4\times 4$ Pfaffian & $2^{2N}$ Fock ($N = 1, 2, 4$) |
| Triple-oracle physical weight $w_{\mathrm{Fock}} = w_{\mathrm{Pfaffian}} = w_{\mathrm{Thouless}}$ & zero-weight guard | **Exact finite-size theorem / oracle** | `< 1e-13` Fock vs Pfaffian, `< 1e-12` Thouless vs Pfaffian |
| `#29 A05` Zeeman-absorption shift $\boldsymbol{\lambda}_i' = \boldsymbol{\lambda}_i - \Delta C_Z^T \mathbf{h}_i$ (unrestricted $\boldsymbol{\lambda}$) vs restricted/quartic breakdown | **Proved exact KKT equivalence** (and explicit counterexamples) | `|\Delta E| < 1e-12`, `\|\Delta\lambda\| < 1e-10`; breaks for $\boldsymbol{\lambda}=0$, scalar ansatz, and $\eta_{\mathrm{ex}}$ shift |
| 4-sublattice Klein duality $(K, J) \leftrightarrow (K + 2J, -J)$ (FM $\leftrightarrow$ Stripy, Néel $\leftrightarrow$ Zigzag) | **Proved exact unitary equivalence** (for $\Gamma = \Gamma' = D = 0, \mathbf{h} = \mathbf{0}$) | `< 1e-12` across 8-site periodic spin-ED, 4-site open-star Fock, 4-site rectangular & $2\times 2$ Bloch scMFT |
| Polarized KKT multiplier $\boldsymbol{\lambda}_{\mathrm{v2}}^* = -\mathbf{h}_{\mathrm{eff}}$, Bloch-sphere saturation, and $-\mathbb{J} \succ 0$ vs $\det \mathbb{J} < 0$ | **Proved exact analytical formula** (site-factorized Gaussian manifold) | `< 1e-14` Bloch self-consistency; explicit $\det\mathbb{J} < 0$ indefinite witness at $(K=-1, \Gamma=-1.2)$ |
| Momentum-resolved static RPA $\chi_{\mathrm{MF}}(\mathbf{q})$ and fluctuation Hessian $\mathcal{H}_{\mathrm{fluct}}(\mathbf{q}) = I + S(\mathbf{q})\mathcal{W}(\mathbf{q})S(\mathbf{q})$ | **Exact within unprojected 2-site KKT-Gaussian scMFT** (approximates true spin fluctuations) | `diff = 2.11e-8` at $\Gamma$ dressed susceptibility vs `response.py` FD; `diff = 2.70e-12` at $M$ bare spin bubble $\chi_0^{\mathrm{spin}}$ vs folded 4-site FD; $C_3$ & inversion `< 1e-12` |
| Phase-boundary locations & multi-cell projected ordering | **Controlled Gaussian RPA prediction / open hypothesis** (requires projected multi-cell + external ED/DMRG checks) | Candidate `HC-04` hypothesis below |

---

## 3. Exact Analytical Pillars

### 3.1 Four-Sublattice Klein Duality (`T_Klein`)

For the Kitaev–Heisenberg model ($\Gamma = \Gamma' = D = 0, \mathbf{h} = \mathbf{0}$), the Klein four-group $V_4 = \{I, R_X, R_Y, R_Z\} \subset \mathrm{SO}(3)$ [Chaloupka & Khaliullin 2015, `arXiv:1502.02587`; Kimchi & Vishwanath 2014, `arXiv:1303.3290`, Sec. III] lifts cleanly into diagonal $\mathrm{SO}(4)$ Majorana matrices $O_s = \operatorname{diag}(1, (R_s)_{xx}, (R_s)_{yy}, (R_s)_{zz})$ that preserve local parity $D_s$ and map $(K, J) \mapsto (K + 2J, -J)$:

- **On `make_honeycomb_supercell(2, 2)` (8 sites):** Klein labels are strictly periodic with zero boundary twist ($R_{s_i} R_{s_j} = R_{\gamma_b}$ on every bond), so `T_Klein` is an exact pointwise unitary equivalence for *arbitrary* states, spin orientations, and k-grids.
- **On `make_honeycomb_4site_rectangular()` (4 sites):** Because rectangular translations $A_1 = \mathbf{a}_1 - \mathbf{a}_2$ and $A_2 = \mathbf{a}_1 + \mathbf{a}_2$ shift the Klein labeling by $R_Z$, bond correlators carry the exact quasi-periodic twist $\tilde{U}_b = O_{s_i} U_b O_{s_j} O_Z^{n_1 + n_2}$, which is exact on any even $N_1 \times N_2$ BZ mesh for all $O_Z$-block-diagonal states (including $z$-FM $\leftrightarrow$ $z$-Stripy, $z$-Néel $\leftrightarrow$ $z$-Zigzag, and Kitaev QSLs). Note that $\mathbf{q}\cdot(A_1, A_2) \bmod 1 = (0, 0)$ holds only at $M_3 = (\frac{1}{2}, \frac{1}{2})$, whereas $M_1 = (\frac{1}{2}, 0)$ and $M_2 = (0, \frac{1}{2})$ carry $(\frac{1}{2}, \frac{1}{2})$ twist phase in the rectangular cell and require `make_honeycomb_supercell(2, 2)` (8 sites) or oblique 4-site supercells.
- **Exact anchor points:**
  1. $J = 0$ ($K = \pm 1$): exact fixed points of `T_Klein` (pure Kitaev spin liquids).
  2. $K = -J$: anti-symmetric dual rays $(-J, J) \leftrightarrow (+J, -J)$ with identical spectra and energies.
  3. $K = -2J$: exact hidden-$\mathrm{SU}(2)$ Heisenberg duals—at $(K, J) = (-2, +1)$, the exact quantum ground state is the classical Stripy product state ($E_0/N = -\frac{3}{2}|J|$ in Pauli units), dual to the pure ferromagnetic Heisenberg model $(0, -1)$.

### 3.2 Polarized-Limit KKT Law & Exact $-\mathbb{J} \succ 0$ Gauge-Stability Surface

In Pauli normalization (`ModelParameters`), the symmetric coordination tensor around any honeycomb vertex is $\mathbb{J}_{\mathrm{P}} = \sum_{c=1}^3 \frac{1}{2}(\mathbf{J}_c + \mathbf{J}_c^T)$ ($\mathbb{J}_{\mathrm{spin}} = 4\mathbb{J}_{\mathrm{P}}$). For isotropic $(J, K, \Gamma, \Gamma')$:
$$
\operatorname{spec}(\mathbb{J}_{\mathrm{P}}) = \bigl\{\,3J + K + 2\Gamma + 4\Gamma',\;\; 3J + K - \Gamma - 2\Gamma'\;\text{(2-fold)}\,\bigr\}.
$$
At the site-factorized KKT saddle ($\mathbf{g} = \mathbf{0}$), $\boldsymbol{\lambda}_{\mathrm{v2}}^* = -\mathbf{h}_{\mathrm{eff}} = -(\mathbf{h}_{\mathrm{spin}} - \mathbb{J}_{\mathrm{spin}}\mathbf{m}^*)$ ($\boldsymbol{\lambda}_{\mathrm{kmf}}^* = \mathbf{h}_{\mathrm{P}} - \mathbb{J}_{\mathrm{P}}\mathbf{M}_{\mathrm{P}}$ at $\eta = -1$), decoupling the energy into
$$
f(\mathbf{m}, \mathbf{g}; \boldsymbol{\lambda}^*) = \frac{1}{2}\mathbf{m}^T\mathbb{J}_{\mathrm{spin}}\mathbf{m} - \mathbf{h}_{\mathrm{spin}}^T\mathbf{m} - \frac{\eta^2}{2}\mathbf{g}^T\mathbb{J}_{\mathrm{spin}}\mathbf{g}.
$$
Two sharp analytical boundaries govern numerical continuation:
1. **Exact gauge stability requires $-\mathbb{J} \succ 0$** (strictly stronger than $\det\mathbb{J} < 0$):
   $$
   -\mathbb{J} \succ 0 \;\Longleftrightarrow\; 3J + K < 0 \;\;\text{and}\;\; (3J + K) - 2\Gamma' < \Gamma < -\frac{1}{2}(3J + K) - 2\Gamma'.
   $$
   At $(K = -1, J = 0, \Gamma' = 0)$, the open gauge-stability window is $\Gamma \in (-1.0, +0.5)$. Stepping to $\Gamma = -1.2$ yields $\det\mathbb{J} < 0$ while $-\mathbb{J}$ has two negative eigenvalues—confirming that checking $\det\mathbb{J} < 0$ alone is unsound.
2. **Bloch-sphere saturation vs. interior minimum:** Whenever $-\mathbb{J} \succ 0$, the physical curvature $+\mathbb{J} \prec 0$ forces the equilibrium magnetization onto the Bloch-sphere boundary $\|\mathbf{m}^*\|_2 = \frac{1}{2}$ (exact trust-region QCQP solved in `_solve_ball_qcqp`), whereas an interior minimum $\mathbf{m}^* = \mathbb{J}^{-1}\mathbf{h}$ exists only in the antiferromagnetic regime $\mathbb{J} \succ 0$ where $-\mathbb{J} \prec 0$ makes the unprojected gauge curvature unstable.

---

## 4. Momentum-Resolved RPA Susceptibility $\chi_{\mathrm{MF}}(\mathbf{q})$ Skeleton

Evaluating the exact KKT-projected static bare bubble $\chi_0^{\mathrm{KKT}}(\mathbf{q}) = \chi_{xx}^{(0)} - \chi_{xg}^{(0)}(\chi_{gg}^{(0)})^+\chi_{gx}^{(0)}$ and whitened Hermitian Gaussian fluctuation Hessian [Thouless 1960, `doi:10.1016/0029-5582(60)90048-1`; Kitaev 2006, `arXiv:cond-mat/0506438`; Fu, Knolle & Perkins 2018, `arXiv:1801.09713`; Pedrocchi, Chesi & Loss 2011, `arXiv:1105.4573`] $\mathcal{H}_{\mathrm{fluct}}(\mathbf{q}) = I + S(\mathbf{q})\mathcal{W}(\mathbf{q})S(\mathbf{q})$ around the converged 2-site scMFT QSL over the sampled non-Dirac $10\times 10$ BZ mesh ($6\times 6$ $\mathbf{q}$-grid plus exact $\Gamma, M_{1..3}, K_{1..2}$; stability is classified over these sampled momenta) gives the following live-verified instability map:

| Parameter Ray ($K = -1$) | Spin Channel (Hartree+KKT) $\mathbf{q}^*$, $\lambda_{\min}$, $\chi_{\max}$ | Full Channel (Hartree+Fock+KKT) $\mathbf{q}^*$, $\lambda_{\min}$ | Polarized $-\mathbb{J} \succ 0$ | Required Minimal Unit Cell |
|---|---|---|---|---|
| Pure Kitaev ($J = \Gamma = \Gamma' = 0$) | Stable on sampled grid ($\lambda_{\min} = +0.5700$, $\chi_{\max} = 0.754$) | Stable on sampled grid ($+0.2159$) | True | 2-site (`primitive_2site`) |
| FM Heisenberg $J = -0.30$ | $\Gamma$ (`2site_Gamma`), $+0.3850$, $0.841$ | Stable ($+0.2039$) | True | 2-site (first-order FM vs QSL) |
| AFM Heisenberg $J = +0.25$ | $M$ (`4site_M_zigzag_stripy`), $+0.3168$, $1.725$ | Stable ($+0.2145$) | True | 4-site `M3` / `supercell(2, 2)` 8-site (Stripy) |
| AFM Heisenberg $J = +0.35$ | $M$ (`4site_M_zigzag_stripy`), $+0.3195$, $1.578$ | **$K$ unstable (`-0.1424`)** (`6site_K_120deg`) | **False** ($J > 1/3$) | 4/8-site + $\sqrt{3}\times\sqrt{3}$ 6-site (`supercell(3, 3)` 18-site) |
| Pure $\Gamma = -0.50$ | **$K$ unstable (`-0.1569`)** (`6site_K_120deg`, $\chi_{\max} = 4.597$) | **$K$ unstable (`-0.2030`)** (`6site_K_120deg`) | True | $\sqrt{3}\times\sqrt{3}$ 6-site (`supercell(3, 3)` 18-site, 120°/spiral) |
| Pure $\Gamma = +0.40$ | $K$ (`6site_K_120deg`), $+0.3315$, $1.441$ | $K$ (`6site_K_120deg`), $+0.2036$ | True | $\sqrt{3}\times\sqrt{3}$ 6-site (`supercell(3, 3)` 18-site, $\Gamma$-SL/120°) |
| Pure $\Gamma = +0.60$ | Incommensurate, $+0.0434$, $\chi_{\max} = 11.717$ | **$\Gamma$ unstable (`-0.7024`)** | **False** ($\Gamma > 0.5$) | Multi-cell supercell (`>= 6`-site) |
| $\alpha$-$\mathrm{RuCl}_3$-like $\Gamma = +0.50, \Gamma' = -0.10$ | $M$ (`4site_M_zigzag_stripy`), $+0.0633$, $\chi_{\max} = 7.917$ | **$K$ unstable (`-0.2163`)** | True ($\Gamma < 0.7$) | 8-site `supercell(2, 2)` (4-site at `M3`) + 6/18-site check |
| $\alpha$-$\mathrm{RuCl}_3$-like $\Gamma = +0.55, \Gamma' = -0.10$ | **$M$ unstable (`-0.0144`)** (`4site_M_zigzag_stripy`, Zigzag) | **$K$ unstable (`-0.4355`)** | True ($\Gamma < 0.7$) | **8-site `supercell(2, 2)` / 4-site mandatory** + 6/18-site check |

**Key Structural Insight:** Comparing the spin-only (Hartree+KKT) and full (Hartree+Fock+KKT) fluctuation Hessians exposes two distinct physical instability mechanisms:
1. **Magnetic ordering instabilities** driven by $\mathcal{J}_H(\mathbf{q})$: $\Gamma$-FM ($J < 0$), $M$-Stripy ($J > 0, K < 0$), $M$-Zigzag ($\Gamma > 0, \Gamma' < 0$ or $K > 0, J < 0$), and $K$-120° ($\Gamma < 0$ and moderate $\Gamma > 0$).
2. **Bond / dimerization / flux-hybridization instabilities** driven by the Fock kernel $\mathcal{K}_b$ at $K$ (`(1/3, 2/3)`), which go soft *before* the spin channel at $J \gtrsim 0.33$ and $\Gamma \ge 0.50, \Gamma' = -0.10$—confirming that 6-site $\sqrt{3}\times\sqrt{3}$ / 18-site `supercell(3, 3)` checks are essential alongside 4-site/8-site sweeps in those windows. The resulting projected multi-cell phase ordering remains an **open hypothesis** to be tested directly under Wave-3 Gutzwiller-projected sweeps rather than inferred from bare RPA eigenvalues alone.

---

## 5. Proposed `HC-04.yaml` Pre-Registration Candidate Thresholds (For `⭐ PI` Ratification)

> **Governance Note:** Per Rule 08, `support_if` and `refute_if` thresholds are strictly `⭐ PI`-owned. The draft fields below are **unratified candidate proposals** grounded in the live residuals above; `doc/hypotheses/HC-04.yaml` must **not** be created or locked without explicit `⭐ PI` approval.

```yaml
# DRAFT CANDIDATE FOR PI REVIEW — NOT LOCKED
id: HC-04
title: Extended J-K-Gamma-Gamma'-h Phase-Diagram Skeleton, Klein Duality, RPA Unit-Cell Selection & Physical Projection Gate
stream: phase-diagram-and-projection
wave: Wave-3
status: draft_proposal
statement: >-
  Across the extended J-K-Gamma-Gamma'-h honeycomb phase diagram, (i) 4-sublattice Klein duality
  maps (K, J) <-> (K + 2J, -J) identically across exact small clusters and multi-sublattice scMFT,
  (ii) momentum-resolved static RPA H_fluct(q) around the 2-site QSL predicts the minimal magnetic
  unit cell (2-site Gamma, 4-site M Stripy/Zigzag, 6-site K 120-deg, or incommensurate supercell)
  needed before dense multi-cell sweeps, and (iii) enforcing the positive-weight (w > 1e-14)
  Gutzwiller projection gate resolves every unprojected eta=-1 branch-ordering artifact relative to
  exact ED / projected variational upper bounds.
candidate_thresholds_for_pi_review:
  support_if:
    - "Klein duality energy & spectrum residual |E(K,J) - E(K+2J,-J)| <= 1e-12 across 4-site rectangular scMFT, 2x2 supercell scMFT, 8-site periodic ED, and 4-site open-star Fock"
    - "Polarized KKT multiplier residual ||lambda_v2^* + h_eff||_inf <= 1e-12 and Bloch-map self-consistency <= 1e-12 throughout the exact -J > 0 stability window"
    - "Dressed static RPA uniform susceptibility matches response.py central difference to <= 1e-5 at Gamma, bare spin bubble chi0_spin matches folded 4-site FD at M3 to <= 1e-10, and C3/inversion symmetries hold to <= 1e-12"
    - "Every multi-cell phase-diagram winner retained for physical ranking passes physical weight w > 1e-14, KKT gauge residual <= 1e-10, and exact/VMC projected variational ordering (E_ED <= E_VAP <= E_PAV within 2*sigma BCa CI)"
    - "Hypothesis under test: where RPA predicts M-point or K-point softening (lambda_min(H_fluct) <= 0), the corresponding commensurate enlarged cell—make_honeycomb_4site_rectangular (4 sites) for M3=(0.5,0.5) or make_honeycomb_supercell(2, 2) (8 sites) / oblique 4-site cell for M1=(0.5,0) and M2=(0,0.5), and the minimal sqrt(3)xsqrt(3) 6-site cell or make_honeycomb_supercell(3, 3) (18 sites) for K—yields strictly lower projected variational energy than the 2-site QSL"
  refute_if:
    - "Any Kitaev-Heisenberg Klein-dual pair violates |E(K,J) - E(K+2J,-J)| > 1e-9 or breaks FM <-> Stripy / Neel <-> Zigzag correspondence"
    - "Static RPA Gamma susceptibility diverges from response.py FD by > 1e-3 on converged gapped states"
    - "A zero-weight (w <= 1e-14) or projection-inverted unprojected eta=-1 root is admitted as a physical phase winner without raising ZeroPhysicalWeightError / projection reranking"
    - "Enlarged-cell multi-basin projected sweeps discover a lower-energy commensurate order missed by the RPA q^* classification across the tested rays (indicates a first-order transition invisible to local 2-site Hessian; must be logged in LOG_DISCOVERY_AND_PIVOTS.md)"
```

---

## 6. Ownership Summary (`Agent vs. ⭐ PI`)

- **Agent (`🟦 Blue`, completed in this track):** Implemented and verified the `#27 F0–F2` / `#29 A05` projection & Zeeman oracles, the exact 4-sublattice Klein duality operator, the $-\mathbb{J} \succ 0$ polarized stability analyzer, the momentum-resolved static RPA $\chi_{\mathrm{MF}}(\mathbf{q})$ engine, and this pre-registration skeleton note.
- **`⭐ PI` decision needed:** Review and ratify (or adjust) the proposed `HC-04` `support_if` / `refute_if` thresholds and parameter rays above before locking `doc/hypotheses/HC-04.yaml` and authorizing dense 4-site (`M3`) / 8-site `supercell(2, 2)` (`M1, M2, M3`) / 6-site $\sqrt{3}\times\sqrt{3}$ / 18-site `supercell(3, 3)` (`K`) projected phase-diagram sweeps (`Wave 3`).
