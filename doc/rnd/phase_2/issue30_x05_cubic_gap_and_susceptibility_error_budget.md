# Track F4-04 (`kitaev-mf#30` / `IDEA-001`): Closed-Form Auxiliary BZ Integral & Quantitative Weak-Field Error Budget

**Status:** Analytical `IDEA-001` closure for auxiliary KKT `scMFT` + quantitative `#30` / `MF-R01` / `MF-R02` error budget against ingested external spin-ED anchors (`data/external/kitaev_numerics/zero_field_susceptibility_n8_n12_n18.dat` from `kitaev-numerics#31`). Physical weak-field cubic mass $C_{\mathrm{phys}}$ remains explicitly slotted and blocked under cross-repository contract **`X-05`** (`lufreitas0000/kitaev-walk-geometry#16`).

**Branch / Lineage:** `feat/f4-issue12-exact-pt-and-issue30-bz-integral` (incorporates `main` @ `00b69ed` and targets `main`).

**Companion Code & Tests:**
- [auxiliary_gap_analytic.py](../../../src/kitaev_mf/services/auxiliary_gap_analytic.py), [external_chi_anchors.py](../../../src/kitaev_mf/services/external_chi_anchors.py) & [test_issue30_auxiliary_gap_analytic.py](../../../test/unit/test_issue30_auxiliary_gap_analytic.py) (`F4-04`, `#30` & `IDEA-001`)
- Non-production local comparison oracles (`ADR-003`): [exact_pt_contracts.py](../../../test/oracles/exact_pt_contracts.py), [exact_pt_spin_oracles.py](../../../test/oracles/exact_pt_spin_oracles.py) & [test_issue12_exact_pt_contracts.py](../../../test/unit/test_issue12_exact_pt_contracts.py) (`F4-02`, `#12` & `W001-FND-02..05`)
- Ingested external anchor: `data/external/kitaev_numerics/zero_field_susceptibility_n8_n12_n18.dat` (`git_sha = 7df0f77177a1c224f1973cd095b15357af616fc0`, `sha256 = ddfa082714e5409f40eb21cc3144a8cb5fc07dfc5f4f3ab7bf9be60cd6f92c9c`)

---

## 1. Plain-Language Conclusion & Why It Matters

We have **closed `IDEA-001` analytically to 15 significant digits** and constructed the quantitative weak-field error budget required by `kitaev-mf#30` (`MF-R01`, `MF-R02`) without modifying any locked hypothesis thresholds (`HC-01..03.yaml`).

Three clear physical conclusions govern how auxiliary 4-Majorana KKT mean-field theory (`scMFT`) relates to exact spin physics at weak $[111]$ magnetic fields:

1. **Exact 1D Elliptic Solution of Auxiliary KKT `scMFT` (`IDEA-001` Closed):**
   Because the $\mathcal{O}(h)$ off-diagonal Fock bond shift $(\delta U_b)_{0\gamma}$ vanishes identically pointwise across the Brillouin zone, the entire self-consistent weak-field linear response decouples per Cartesian axis into a $2 \times 2$ closed system controlled by just two exact Brillouin-zone constants: the Borwein–Nuyens–Straub–Wan (2011) 3-step walk constant $W_3(1)$ and one 1D complete-elliptic-integral honeycomb-DOS resolvent $I_0(v)$. This yields:
   - Exact continuum canonical cubic gap coefficient: **$c_{\mathrm{MF}}^{\mathrm{cont}} = 10.641799801488\dots\,|K|^{-2}$** (explaining why `HC-01`'s finite-$h=0.01$ extrapolation landed at `10.641666`, a `-1.34e-4` finite-field/Dirac-mesh residual, and matching non-Dirac `cubic_gap_perturbation.py` extrapolations to `4.20e-11`);
   - Exact KKT multiplier ratio: **$\|\boldsymbol{\lambda}^*\|_2 / h = 2.237565801497\dots$** (refuting the legacy Phase-1 empirical guess $\sqrt{5} = 2.2360679775$, which sits $-0.0670\%$ below the true elliptic constant);
   - Exact zero-field auxiliary Pauli susceptibility (per site, isotropic): **$\chi_{\mathrm{MF}}^{\mathrm{Pauli}} = 0.753620313431\dots\,|K|^{-1}$** ($\chi_{\mathrm{MF}}^{S=1/2} = 0.188405078358\dots\,|K|^{-1}$).
2. **Discrepancy Relative to Finite-Torus `kitaev-numerics#31` Spin-ED (`MF-R01`/`MF-R02`):**
   Comparing the exact **thermodynamic continuum** auxiliary KKT `scMFT` susceptibility ($\chi_{\mathrm{MF}}^{\mathrm{Pauli, cont}} = 0.753620313431\,|K|^{-1}$, $\chi_{\mathrm{MF}}^{S=1/2} = 0.188405078358\,|K|^{-1}$) against finite periodic tori in `kitaev-numerics#31` shows ratios $2.8591\times$ ($N=8$, $2\times 2$), $3.8292\times$ / $4.5880\times$ ($N=12$, $2\times 3$), and **$4.4360\times$** on $3 \times 3$ ($N = 18$, $\chi_{\mathrm{ED}}^{[111]} = 3.343038701081$ Pauli / $0.835759675270$ $S=\tfrac{1}{2}$, the smallest periodic torus whose ground manifold sits strictly in the zero-flux sector). Physically, auxiliary `scMFT` replaces the soft physical two-vison excitation gap ($\Delta_{\mathrm{flux}} = +0.2169\,|K|$ on $3\times 3$) with a rigid flat $b$-dimer gap ($E_g = 2|K|v \approx 1.04973\,|K|$, $2 E_g \approx 2.09946\,|K|$), while the KKT counter-field satisfies $P_{\mathrm{phys}} H_\lambda P_{\mathrm{phys}} \equiv 0$; isolating the exact spin finite-size residual beyond $3\times 3$ requires matched-geometry comparisons or controlled spin-ED extrapolations outside `kitaev-mf`.
3. **Physical $C_{\mathrm{phys}}$ Remains Properly Blocked Under `X-05`:**
   Neither the auxiliary KKT prefactor ($10.6418\,h^3$) nor legacy `t15`'s uncontrolled static scalar-denominator proxy ($4 / 0.2641^2 = 57.3486\,h^3$, $5.389\times$ above `scMFT`) represents the true physical third-order cubic mass $C_{\mathrm{phys}}$, which stays explicitly slotted for SHA-256-verified full-$Q$ virtual-flux resolvent exports from `kitaev-walk-geometry#16`.

---

## 2. Exact Analytical Derivation of `IDEA-001`

### 2.1 Zero-Field Pure-Kitaev Background & Borwein Constant $W_3(1)$

In `kitaev-mf` Pauli normalization ($K = -|K| = -1$, $H_{\mathrm{can}}(\mathbf{k}) = 4 H_{\mathrm{Bloch}}(\mathbf{k})$), the zero-field flux-free fixed point ($u_g = +1, V^{(0)} = 0, \boldsymbol{\lambda}^{(0)} = 0$) decouples into a dispersive matter channel $\pm \varepsilon_0(\mathbf{k}) = \pm 2|K|\,|f(\mathbf{k})|$ with $f(\mathbf{k}) = 1 + e^{-2\pi i k_2} + e^{-2\pi i k_1}$ and three flat gauge-dimer channels $\pm E_g = \pm 2|K|v$, where
$$
v \equiv |\bar{u}_0| = \frac{1}{3} W_3(1), \qquad W_3(1) = \int_{[0,1]^2} |f(\mathbf{k})|\, d^2k.
$$
By Borwein, Nuyens, Straub & Wan (2011, Example 5 in preprint), $W_3(1)$ has the exact closed-form Gamma evaluation:
$$
W_3(1) = \frac{3 \cdot 2^{1/3}}{16 \pi^4}\Gamma\!\left(\frac{1}{3}\right)^6 + \frac{32 \pi^2}{2^{1/3}\Gamma(1/3)^6} = 1.574597237551893657\dots,
$$
giving $v = 0.524865745850631219\dots$, $E_g = 1.049731491701262438\dots\,|K|$, and canonical gauge dimer gap $2 E_g = 4|K|v = 2.099462983402524877\dots\,|K|$.

### 2.2 Reduction of the Auxiliary Linear Response to a Single 1D Elliptic Integral

Applying a weak uniform field $\mathbf{h} = (h_x, h_y, h_z)$ produces the on-site skew matrix $B_s = \sum_\gamma (\alpha_\gamma N^\gamma + \lambda_\gamma G_{\mathrm{gauge}}^\gamma)$ with $\alpha_\gamma = \lambda_\gamma - 2 h_\gamma - 2|K| m_\gamma$ (combining KKT multiplier, bare Zeeman $-2 h_\gamma N^\gamma$, and Hartree exchange $-2|K| m_\gamma N^\gamma$ from the single $\gamma$-bond per site, where $m_\gamma = \langle \sigma_s^\gamma \rangle = (V_s)_{0,\gamma}$).

Direct first-order perturbation of $P(\mathbf{k}) = 2\Pi^-(\mathbf{k})$ around $H_0(\mathbf{k}) = H_0^{(0)} \oplus \bigoplus_{\gamma=1}^3 H_0^{(\gamma)}$ establishes three exact identities:
1. **Pointwise Cancellation of $\mathcal{O}(h)$ Fock Bond Mixing:** $(\delta P_{AB}^{(0\gamma)}(\mathbf{k})) \equiv 0$ identically at every $\mathbf{k}$, so $(\delta U_b)_{0\gamma} = \mathcal{O}(h^2)$ drops completely out of the $\mathcal{O}(h)$ self-consistency loop.
2. **Exact Matter–Gauge Bubble via $C_3$ Averaging & Honeycomb DOS:**
   $$
   m_\gamma = -\mathcal{J}_{\mathrm{mg}}\,\alpha_\gamma, \qquad
   \mathcal{J}_{\mathrm{mg}} = \frac{1}{2|K|} \int_{[0,1]^2} \frac{1 + \frac{1}{3}|f(\mathbf{k})|}{|f(\mathbf{k})| + v}\, d^2k
   = \frac{1}{|K|}\left[\frac{1}{6} + \frac{3 - v}{6}\, I_0(v)\right],
   $$
   where $I_0(v) = \int_0^3 \frac{\rho_{\mathrm{hc}}(x)}{x + v}\, dx$ uses the exact normalized honeycomb density of states (Hobson & Nierenberg 1953):
   $$
   \rho_{\mathrm{hc}}(x) = \frac{2x}{\pi^2\sqrt{Z_0(x)}}\, K\!\left(\frac{Z_1(x)}{Z_0(x)}\right), \qquad
   \{Z_0(x), Z_1(x)\} = \left\{\frac{(3-x)(1+x)^3}{4},\; 4x\right\} \;\; (Z_0 \ge Z_1),
   $$
   with cancellation-free complementary modulus $1 - m = \frac{|1-x|^3(3+x)}{4 Z_0(x)}$ evaluated via `scipy.special.ellipkm1` and quartic-stretched 256-node Gauss–Legendre quadrature ($x = 1 - t^4$ on $(0,1)$ and $x = 1 + 2 t^4$ on $(1,3)$). This agrees with 45-digit `mpmath` AGM quadrature to `2.22e-16` (1 ULP of IEEE 754 float64):
   $$
   I_0(v) = 0.544978259921615086\dots, \qquad \mathcal{J}_{\mathrm{mg}} = 0.391482393149784599\dots\,|K|^{-1}.
   $$
3. **Exact Gauge–Gauge KKT Constraint:** Because $\int_{\mathrm{BZ}} \cos(\phi_\alpha(\mathbf{k}) - \phi_\beta(\mathbf{k}))\, d^2k = 0$, the gauge-sector response is purely local, $(\delta V_s)_{\alpha\beta} = -\lambda_\gamma / (4|K|v)$. Enforcing $\operatorname{tr}(G^\gamma \delta V_s) = 0$ fixes $\lambda_\gamma = 4|K|v\, m_\gamma = 2 E_g\, m_\gamma$.

Solving the resulting $2 \times 2$ system gives exact closed-form expressions for every $\mathcal{O}(h)$ response coefficient:
$$
\chi_{\mathrm{MF}}^{\mathrm{Pauli}} = \frac{m_\gamma}{h_\gamma} = \frac{2\mathcal{J}_{\mathrm{mg}}}{1 + 2|K|(2v - 1)\mathcal{J}_{\mathrm{mg}}} = 0.7536203134314784\dots\,|K|^{-1},
$$
$$
r_\lambda = \frac{\lambda_s^\gamma}{h_\gamma} = 4|K|v\,\chi_{\mathrm{MF}}^{\mathrm{Pauli}} = 1.5821979515895975\dots, \qquad
\frac{\|\boldsymbol{\lambda}^*\|_2}{h} = \sqrt{2}\,r_\lambda = 2.2375658014969384\dots,
$$
$$
r_\alpha = \frac{\alpha_\gamma}{h_\gamma} = -\frac{2}{1 + 2|K|(2v - 1)\mathcal{J}_{\mathrm{mg}}} = -1.9250426752733593\dots
$$

### 2.3 Exact Third-Order Chiral Dirac Mass, Normalization Audit & 5th-Order $Z$-Factor

Evaluating the dressed third-order Feshbach–Schur operator $H_{\mathrm{eff}}^{(3)}(\mathbf{K}) = P\,\delta V_{PQ}(H_0^{(Q)})^{-1}\delta V_{QQ}(H_0^{(Q)})^{-1}\delta V_{QP} P$ at $\mathbf{K} = (1/3, 2/3)$ where $(H_0^{(Q)})^{-1} = H_0^{(Q)} / E_g^2$ gives the exact signed Dirac mass and canonical band separation:
$$
m_{\mathrm{Dirac}}(\mathbf{h}) = +\frac{3\sqrt{3}\, r_\alpha^2 r_\lambda}{E_g^2}\, h_x h_y h_z + \mathcal{O}(\|\mathbf{h}\|^5), \qquad
\Delta_{\mathrm{can}}(\mathbf{h}) = 4\Delta_K^{\mathrm{MF}}(\mathbf{h}) = 2|m_{\mathrm{Dirac}}(\mathbf{h})| = \frac{6\sqrt{3}\, r_\alpha^2 r_\lambda}{E_g^2}\, |h_x h_y h_z|.
$$
Along $[111]$ ($h_x = h_y = h_z = h / \sqrt{3} \implies h_x h_y h_z = h^3 / (3\sqrt{3})$), the $3\sqrt{3}$ cancels cleanly (noting $\mathcal{J}_{\mathrm{mg}} \propto |K|^{-1}$):
$$
c_{\mathrm{MF}}^{\mathrm{cont}} \equiv \lim_{h\to 0}\lim_{N_k\to\infty} \frac{\Delta_{\mathrm{can}}(h)}{h^3}
= \frac{2\, r_\alpha^2 r_\lambda}{E_g^2}
= \frac{16\,\mathcal{J}_{\mathrm{mg}}}{|K|\, v\,\bigl(1 + 2|K|(2v - 1)\mathcal{J}_{\mathrm{mg}}\bigr)^3}
= \mathbf{10.641799801488216}\dots\,|K|^{-2}.
$$

| Quantity / Convention | Exact Relation to $c_{\mathrm{MF}}^{\mathrm{cont}}$ | 15-Digit Value ($|K|=1$) | Verification Anchor |
|---|---|---|---|
| Canonical band separation $\Delta_{\mathrm{can}} / h^3$ along $[111]$ (Pauli) | $1 \times c_{\mathrm{MF}}^{\mathrm{cont}}$ | `10.641799801488220` | `4.20e-11` vs $N_k\to\infty$; `1.47e-10` vs $N_k=25$ scMFT |
| Positive eigenenergy $|m_{\mathrm{Dirac}}| / h^3$ along $[111]$ (Pauli) | $\frac{1}{2}\, c_{\mathrm{MF}}^{\mathrm{cont}}$ | `5.320899900744110` | Flips sign identically for `-[111]` & `[1,1,-1]` |
| Bloch-matrix gap $\Delta_K^{\mathrm{MF}} / h^3$ (`H_Bloch = (i/4)M`) | $\frac{1}{4}\, c_{\mathrm{MF}}^{\mathrm{cont}}$ | `2.660449950372055` | Exact $1/4$ ratio (`< 1e-14`) |
| General-angle canonical prefactor $\Delta_{\mathrm{can}} / |h_x h_y h_z|$ (Pauli) | $3\sqrt{3}\, c_{\mathrm{MF}}^{\mathrm{cont}}$ | `55.296413820461972` | Vanishes (`< 1e-12`) on `[1,1,0]` ($h_z = 0$) |
| Spin-$1/2$ (`conventions-v3.0`, $S=\sigma/2$, $J_S=4|K|$, $h_S=2 h_P$) | $2\, c_{\mathrm{MF}}^{\mathrm{cont}}\, h_S^3 / J_S^2$ | `21.283599602976441` | Exact $(h_S/2)^3 / (J_S/4)^2 = 2 h_S^3 / J_S^2$ |

**Key Subtlety Diagnostics (Direct scMFT Checks at $N_k = 25, h = 0.01$):**
- **Zero-Component Field (`[1, 1, 0]`):** The signed chiral Dirac mass vanishes identically (`|m_signed|/h^3 = 5.75e-16`), while evaluating `eigvalsh(H(K))` at fixed $\mathbf{K} = (1/3, 2/3)$ shows a `3.80e-4` ($\mathcal{O}(h^2)$) gap purely because breaking $C_3$ shifts the gapless Dirac node in momentum space away from $\mathbf{K}$. Any general-angle benchmark must extract $m_{\mathrm{Dirac}}$ or minimize over $\mathbf{k}$ rather than assuming the node stays pinned at $\mathbf{K}$.
- **5th-Order Wavefunction Renormalization $Z$:** The static Schur complement $S(E=0)$ differs from the exact eigenvalue separation $\Delta_{\mathrm{can}}$ at finite $h$ by $Z = (1 - S'(0))^{-1} = \bigl(1 + (r_\alpha / E_g)^2 h^2\bigr)^{-1} \approx 1 - 3.363\, h^2$, accounting to 4 digits for the `3.363e-4` relative split between `delta_can_direct` and `delta_schur_full` in `hc01_cubic_gap_reconciliation.dat` at $h = 0.01$.
- **Dirac Velocity Softening:** Along $[111]$, the auxiliary Dirac Fermi velocity softens quadratically as $v_F(h) / v_F(0) = 1 - 3.297\, h^2 + \mathcal{O}(h^4)$ toward the spinodal $h_c^* \approx 0.3325\,|K|$.
- **Unconverged `HC-01` Row & `susceptibility_curve.dat` Provenance:** The `h = 0.002, nk = 48` row (`conv = 0`) in `hc01_cubic_gap_reconciliation.dat` reflects slow DIIS convergence when $3 \mid N_k$ puts $\mathbf{K}, \mathbf{K}'$ directly on the grid (where the $\mathcal{O}(h^3)$ Dirac gap is $8.5 \times 10^{-8}$, near `tol = 1e-12`, and induces an $\mathcal{O}(1/N_k^2)$ weight jump vs $\mathcal{O}(1/N_k^3)$ on non-Dirac meshes). Separately, legacy `data/processed/benchmarks/susceptibility_curve.dat` (`chi_zz = 1.48378`) was generated in `scripts/generate_benchmarks.py` with AFM Heisenberg `J = +0.03` on a $16\times 16$ mesh in 2-site-cell normalization—not pure Kitaev $J = 0$ per site (`0.753620`, or `1.507241` per 2-site cell).

---

## 3. Complete Quantitative Error Budget (`kitaev-mf#30` & `X-05`)

### 3.1 Zero-Field Static Susceptibility: Exact Finite-Torus Spin-ED vs. Auxiliary KKT `scMFT` (`MF-R01`, `MF-R02`)

Using the exact finite-torus spin-ED exports from `kitaev-numerics#31` (independently verified to `< 1e-10` on $N = 8, 12$ by `exact_pt_spin_oracles.py`) together with our `F4-02` exhaustive flux-sector taxonomy:

| Geometry ($N$) | Ground Sector (`F4-02` Certified) | $\chi_{\mathrm{ED}}^{\mathrm{iso}}$ (Pauli / $S=\frac{1}{2}$) | $\chi_{\mathrm{ED}}^{\mathrm{adiab}}$ (Pauli / $S=\frac{1}{2}$) | $\chi_{\mathrm{MF}}^{\mathrm{cont}}$ (Pauli / $S=\frac{1}{2}$) | Ratio $\chi_{\mathrm{ED}}^{\mathrm{iso}} / \chi_{\mathrm{MF}}$ | Ratio $\chi_{\mathrm{ED}}^{\mathrm{adiab}} / \chi_{\mathrm{MF}}$ |
|---|---|---:|---:|---:|---:|---:|
| $2\times 2$ ($N = 8$) | $g_0 = 1$, uniform $\pi$-flux ($4$-vison, $\Delta_{\mathrm{flux}} = -0.4561 < 0$) | `2.15470054` / `0.53867513` | `2.15470054` / `0.53867513` | `0.75362031` / `0.18840508` | **2.8591×** | **2.8591×** |
| $2\times 3$ ($N = 12$) | $g_0 = 4$ ($1\times 0$-vison $+$ $3\times 4$-vison, $\Delta_{\mathrm{flux}} = 0$) | `2.88576913` / `0.72144228` | `3.45764764` / `0.86441191` | `0.75362031` / `0.18840508` | **3.8292×** | **4.5880×** |
| $3\times 3$ ($N = 18$) | $g_0 = 3$, strictly zero-flux $P_{\mathrm{ff}}$ ($\Delta_{\mathrm{flux}} = +0.2169 > 0$) | `3.34303870` / `0.83575968` | `3.34303870` / `0.83575968` | `0.75362031` / `0.18840508` | **4.4360×** | **4.4360×** |

Within auxiliary KKT `scMFT` (all values at $|K| = 1$), each error-budget component is separated explicitly:
- **Bare frozen-background bubble vs. KKT-dressed response:** $\chi_0^{\mathrm{bare}} = 2\mathcal{J}_{\mathrm{mg}} = 0.782964786300\,|K|^{-1}$ (Pauli) vs. self-consistent dressed continuum $\chi_{\mathrm{MF}}^{\mathrm{Pauli, cont}} = 0.753620313431\,|K|^{-1}$ (`-3.748%` KKT self-consistency feedback).
- **Operator normalization:** Spin-$1/2$ susceptibility is $\chi^{S=1/2} = \frac{1}{4}\chi^{\mathrm{Pauli}}$ ($\chi_{\mathrm{MF}}^{S=1/2} = 0.188405078358\,|K|^{-1}$).
- **Gaussian discretization & solver error ($N_k = 25$ vs continuum):** $\chi_{\mathrm{MF}}(25) = 0.753488146671$ (relative mesh shift `-1.75376e-4`); controlled finite differences of $e(h) - e(0) = -\frac{1}{2}\chi_{\mathrm{MF}} h^2 + \mathcal{O}(h^4)$ and $m(h) = \chi_{\mathrm{MF}} h + \mathcal{O}(h^3)$ (`h = 0.002, 0.004, 0.008`, Richardson-extrapolated) agree with exact discrete $\chi_{\mathrm{MF}}(25)$ to `2.13e-11` (energy) and `2.20e-10` (magnetization).
- **Finite-torus `kitaev-numerics#31` ED comparison:** Comparing continuum auxiliary KKT theory against the largest currently available periodic torus ($3\times 3$, $N = 18$) gives the finite-$N=18$ discrepancy ratio `4.4360x` (`3.343038701081 / 0.753620313431`); decomposing that `4.4360x` factor into pure Gaussian approximation error versus $N=18 \to \infty$ exact-spin finite-size shift requires matched-torus projected calculations or finite-size ED extrapolation.

### 3.2 Weak-Field Cubic Majorana Gap Error Budget (`[111]`, Pauli $K = -1$)

| Source / Approximation | Epistemic Status | Canonical Gap / $h^3$ | Relative to Exact Auxiliary `c_MF^cont` | Dominant Physical / Numerical Mechanism |
|---|---|---:|---:|---|
| **Exact closed-form auxiliary KKT (`IDEA-001`)** | **Proved exact within unprojected KKT `scMFT`** | **`10.641799801488`** | baseline (`1.0000×`) | Flat $b$-dimer scale $E_g = 2|K|v \approx 1.04973\,|K|$ + KKT $\boldsymbol{\lambda}^*$ ($P_{\mathrm{phys}} H_\lambda P_{\mathrm{phys}} \equiv 0$) |
| `HC-01` continuum extrapolation (`h = 0.01`, $N_k \in \{36, 48, 72\}$) | Numerically verified finite-$h$ `scMFT` regression | `10.641666` | `-1.34e-4` (`-0.00126%`) | Finite-$h$ $\mathcal{O}(h^2)$ $Z$-shift (`-0.00106`) partially offset by $3 \mid N_k$ Dirac-mesh quadratic fit |
| Legacy Phase-1 finite-mesh fit ($16\times 16$, $h \in [0.005, 0.05]$) | Historical finite-mesh `scMFT` fit | `10.3684` (`4 * 2.5921`) | `-0.2734` (`-2.57%`) | Coarse mesh + higher-order $\mathcal{O}(h^5)$ softening up to $h = 0.05$ |
| Legacy `t15` static scalar-denominator proxy ($4 / 0.2641^2$) | **Uncontrolled scalar-denominator heuristic (`W001-FND-04`)** | `57.348649` | **`5.3890×`** | Replaces full-$Q$ many-body resolvent with static scalar gap $\Delta_{\mathrm{flux}} = 0.2641\,|K|$ |
| **Physical $C_{\mathrm{phys}}$ (`X-05` full-$Q$ virtual-flux resolvent)** | **`BLOCKED` (`kitaev-walk-geometry#16`)** | *pending upstream `X-05` export* | *pending* | Must ingest SHA-256 verified full-$Q$ resolvent + parity-consistent matrix elements (`X05PhysicalCubicMassSlot`) |

---

## 4. Ownership Summary (`Agent vs. ⭐ PI`)

- **Agent (`🟦 Blue`, completed in Track `F4-02` + `F4-04`):** Closed `IDEA-001` analytically via Borwein's $W_3(1)$ and 1D elliptic honeycomb-DOS quadrature to 15 digits (`< 1e-10` vs extrapolated `cubic_gap_perturbation.py`), repaired `W001-FND-02..05` in `exact_pt_contracts.py` / `exact_pt_spin_oracles.py` / `t12` / `t14`, cross-checked finite-torus ED susceptibility anchors (`N = 8, 12, 18`), and assembled this `#30` / `X-05` error budget with zero edits to locked `HC-01..03.yaml`.
- **`⭐ PI` decision / upstream gate:** (1) Review `kitaev-mf#12` sector/window defaults before promoting confirmatory Phase-2+ thresholds; (2) await upstream `kitaev-walk-geometry#16` (`X-05`) export to populate `X05PhysicalCubicMassSlot` before unblocking `t15` or modifying KKT production solvers.
