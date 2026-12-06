# Lecture Notes: Constructive Exact Self-Consistency and Fixed-Point Dynamics in the Pure Kitaev Honeycomb Model

**Author:** Lu Freitas · **Version:** `v1.0` (`2026-12-06`)  
**Scope:** Self-contained, step-by-step analytical derivation of the pure-Kitaev Majorana self-consistent mean-field equations, exact linear and nonlinear stability theory for four iterative fixed-point algorithms (Plain Picard, Damped Picard, DIIS/Anderson, Good Broyden), zero-interpolation pixel-exact basin maps (`115,200` exact trajectories per solver), and the weak $[111]$ magnetic-field bifurcation (`QSL±`, `POL`, and mountain-pass `Saddle±`).  
**Conventions:** Unified spin-$\tfrac{1}{2}$ units ($S_j^a = \tfrac{1}{2}\sigma_j^a$, $\mathbf{S}_j^2 = \tfrac{3}{4}\mathbb{1}$), four Hermitian Majoranas per site $\{\gamma_j^\mu, \gamma_k^\nu\} = 2\delta_{jk}\delta^{\mu\nu}\mathbb{1}$ ($\mu \in \{0, x, y, z\}$), Kitaev single-pair lift $\hat{O}_j^a \equiv \hat{L}_j^a - \hat{R}_j^a = \tfrac{\mathrm{i}}{2}\gamma_j^a\gamma_j^0$, and covariance matrix $\Omega_{pq} \equiv \mathrm{i}\langle\gamma^p\gamma^q - \delta_{pq}\mathbb{1}\rangle \in \mathfrak{so}(4N)$.

---

## Lecture 1 — Constructive Exact Reduction of the Pure Kitaev Point ($\mathbf{h} = \mathbf{0}$)

Consider the isotropic ferromagnetic pure Kitaev honeycomb Hamiltonian in spin-$\tfrac{1}{2}$ units ($K_x = K_y = K_z = -|K| < 0$):
$$
H_K = -|K| \sum_{\langle i,j\rangle_c} S_i^c S_j^c,
\qquad
\widehat{H}_K = -|K| \sum_{\langle i,j\rangle_c} \hat{O}_i^c \hat{O}_j^c
= \frac{|K|}{4} \sum_{\langle i,j\rangle_c} \gamma_i^c \gamma_i^0 \gamma_j^c \gamma_j^0,
$$
where every bond $\langle i, j\rangle_c$ ($i \in A$, $j \in B$, type $c \in \{x, y, z\}$) connects sublattice $A$ to sublattice $B$.

### Step 1.1 — Exact Wick Evaluation of the Variational Energy Functional
Using $\{\gamma_i^\mu, \gamma_j^\nu\} = 0$ for $i \neq j$, reorder the quartic bond product into pairs:
$$
\gamma_i^c \gamma_i^0 \gamma_j^c \gamma_j^0 = -(\mathrm{i}\gamma_i^c\gamma_i^0)(\mathrm{i}\gamma_j^c\gamma_j^0)
= +(\mathrm{i}\gamma_i^c\gamma_j^c)(\mathrm{i}\gamma_i^0\gamma_j^0) - (\mathrm{i}\gamma_i^c\gamma_j^0)(\mathrm{i}\gamma_i^0\gamma_j^c).
$$
Evaluating the expectation value in any quasi-free (Gaussian) state $\omega_\Omega$ with site blocks $\mathsf{V}_i^{\mu\nu} = \mathrm{i}\langle\gamma_i^\mu\gamma_i^\nu - \delta^{\mu\nu}\mathbb{1}\rangle$ and directed bond blocks $\mathsf{U}_{ij}^{\mu\nu} = \mathrm{i}\langle\gamma_i^\mu\gamma_j^\nu\rangle$ ($i \in A, j \in B$) yields three Wick contractions per bond (Direct Hartree + Parallel Fock + Crossed Fock, all with exact unit weight $1$ in the $2\mathrm{PI}$ Luttinger–Ward functional):
$$
\omega_\Omega(\widehat{H}_K)
= \frac{|K|}{4} \sum_{\langle i,j\rangle_c}
\Bigl[
-\mathsf{V}_i^{c0}\mathsf{V}_j^{c0}
+ \mathsf{U}_{ij}^{cc}\mathsf{U}_{ij}^{00}
- \mathsf{U}_{ij}^{c0}\mathsf{U}_{ij}^{0c}
\Bigr].
$$

### Step 1.2 — Symmetry Reduction Ladder ($60 \to 5\text{--}6 \to 2+1 \to 2$ Parameters)
On a primitive $2$-site honeycomb unit cell ($N_{\mathrm{sub}} = 2$, $N_{\mathrm{uc}} = N/2$ unit cells, $3$ bonds per unit cell):
1. **Unrestricted translation-invariant ansatz:** $3 \times 16 = 48$ bond entries ($\mathsf{U}_c$) plus $2 \times 6 = 12$ on-site entries ($\mathsf{V}_A, \mathsf{V}_B$) gives $60$ covariance variables plus $6$ gauge multipliers $\boldsymbol{\lambda}_A, \boldsymbol{\lambda}_B$.
2. **$C_3$ spin–bond symmetry + uniform sublattices ($\mathbf{h} \parallel [111]$):** Only $5\text{--}6$ mean-field parameters plus $1$ Lagrange multiplier survive:
   $$
   \chi_b \equiv \mathsf{U}_c^{cc} = \mathrm{i}\langle\gamma_{A,\mathbf{r}}^c \gamma_{B,\mathbf{r}+\boldsymbol{\delta}_c}^c\rangle,
   \quad
   \chi_0 \equiv \mathsf{U}_c^{00} = \mathrm{i}\langle\gamma_{A,\mathbf{r}}^0 \gamma_{B,\mathbf{r}+\boldsymbol{\delta}_c}^0\rangle,
   \quad
   (\chi_{0b}, \chi_{b0}),
   \quad
   (m, g),
   \quad
   \lambda.
   $$
3. **Zero-field unhybridized spin-liquid subspace ($\mathbf{h} = \mathbf{0}$, $m = \chi_{0b} = \chi_{b0} = 0$):** Only **two bond variables plus one Lagrange multiplier** $(\chi_b, \chi_0;\,\lambda)$ remain! Because there are $3$ bonds per $2$ sites ($3N/2$ bonds total), the exact variational energy per site collapses to
   $$
   \frac{E_{\mathrm{var}}(\chi_b, \chi_0)}{N}
   = \frac{1}{N} \cdot \frac{|K|}{4} \cdot \frac{3N}{2}\,\chi_b\chi_0
   = +\frac{3}{8}|K|\,\chi_b\chi_0.
   $$
   Crucially, this energy landscape is a **hyperbolic saddle surface** in $(\chi_b, \chi_0) \in [-1, 1]^2$:
   - Negative energy ($E_{\mathrm{var}} < 0$) lives exclusively in **Quadrant IV** ($\chi_b > 0, \chi_0 < 0$) and **Quadrant II** ($\chi_b < 0, \chi_0 > 0$), where $\chi_0\chi_b < 0$.
   - Positive energy ($E_{\mathrm{var}} > 0$) lives in **Quadrant I** ($\chi_b > 0, \chi_0 > 0$) and **Quadrant III** ($\chi_b < 0, \chi_0 < 0$), where $\chi_0\chi_b > 0$.

### Step 1.3 — Constructive Mean-Field Hamiltonian and Exact $8\times 8$ Bloch Diagonalization
Using $\mathbf{A} = 4\nabla_\Omega \mathcal{E}_\lambda$ and the universal Euler counterterm $E_{\mathrm{const}} = -E^{(2)} = -\frac{3N}{8}|K|\chi_b\chi_0$, differentiate $E_{\mathrm{var}} = \frac{|K|}{4}\sum_{\langle i,j\rangle_c}\mathsf{U}_{ij}^{cc}\mathsf{U}_{ij}^{00}$ with respect to each bond entry (remembering that each unordered pair $(p, q)$ enters $\mathcal{E}$ once while $\mathrm{d}\mathcal{E} = \frac{1}{4}\sum_{p,q}A_{pq}\mathrm{d}\Omega_{pq} = \frac{1}{2}\sum_{p<q}A_{pq}\mathrm{d}\Omega_{pq}$, so $A_{pq} = 2\,\partial \mathcal{E}/\partial \Omega_{pq}$ for $p < q$):
$$
(\mathbf{A}_{ij})_{00} = +\frac{|K|}{2}\,\chi_b,
\qquad
(\mathbf{A}_{ij})_{cc} = +\frac{|K|}{2}\,\chi_0,
\qquad
(\mathbf{A}_{ij})_{\mu\nu} = 0 \text{ otherwise } (i \in A, j \in B \text{ on a } c\text{-bond}).
$$
Let us check the sign carefully! On one bond $(i \in A, j \in B)$, the quadratic tangent Hamiltonian is $\widehat{H}_{\mathrm{MF}} = \frac{\mathrm{i}}{4}\gamma^T \mathbf{A}\gamma + E_{\mathrm{const}} = \frac{\mathrm{i}}{2}\sum_{\langle i,j\rangle_c} [(\mathbf{A}_{ij})_{00}\gamma_i^0\gamma_j^0 + (\mathbf{A}_{ij})_{cc}\gamma_i^c\gamma_j^c] + E_{\mathrm{const}}$. Taking the expectation value gives:
$$
\omega_\Omega(\widehat{H}_{\mathrm{MF}})
= \frac{1}{2}\sum_{\langle i,j\rangle_c}\Bigl(\frac{|K|}{2}\chi_b\cdot \chi_0 + \frac{|K|}{2}\chi_0\cdot\chi_b\Bigr) - \frac{3N}{8}|K|\chi_b\chi_0
= \frac{3N}{4}|K|\chi_b\chi_0 - \frac{3N}{8}|K|\chi_b\chi_0
= +\frac{3N}{8}|K|\chi_b\chi_0 = E_{\mathrm{var}}.
$$
The sign and prefactor match identically!

Now pass to crystal momentum $\mathbf{k}$ via $\gamma_{s,\mathbf{r}}^\mu = \sqrt{\frac{2}{N_{\mathrm{uc}}}}\sum_{\mathbf{k}} \mathrm{e}^{\mathrm{i}\mathbf{k}\cdot\mathbf{r}} \tilde{\gamma}_{s,\mathbf{k}}^\mu$ (with bond displacements $\boldsymbol{\delta}_z = \mathbf{0}$, $\boldsymbol{\delta}_x = -\mathbf{a}_1$, $\boldsymbol{\delta}_y = -\mathbf{a}_2$, structure factor $f(\mathbf{k}) \equiv 1 + \mathrm{e}^{-\mathrm{i}\mathbf{k}\cdot\mathbf{a}_1} + \mathrm{e}^{-\mathrm{i}\mathbf{k}\cdot\mathbf{a}_2}$). At $\lambda = 0$, the $8 \times 8$ Hermitian Bogoliubov–de Gennes (BdG) Bloch matrix $\mathcal{H}(\mathbf{k}) \equiv \mathrm{i}\mathbf{A}(\mathbf{k})$ **block-diagonalizes into four completely decoupled $2 \times 2$ blocks**—one itinerant matter block ($\gamma_A^0, \gamma_B^0$) and three strictly flat dimerized gauge blocks ($\gamma_A^c, \gamma_B^c$ for $c = x, y, z$):
$$
\mathcal{H}_{\text{matter}}(\mathbf{k}) = \frac{|K|}{2}\,\chi_b
\begin{pmatrix}
0 & \mathrm{i} f(\mathbf{k}) \\
-\mathrm{i} f^*(\mathbf{k}) & 0
\end{pmatrix},
\qquad
\mathcal{H}_{\text{gauge},c}(\mathbf{k}) = \frac{|K|}{2}\,\chi_0
\begin{pmatrix}
0 & \mathrm{i}\mathrm{e}^{-\mathrm{i}\mathbf{k}\cdot\boldsymbol{\delta}_c} \\
-\mathrm{i}\mathrm{e}^{+\mathrm{i}\mathbf{k}\cdot\boldsymbol{\delta}_c} & 0
\end{pmatrix}.
$$
Each $2\times 2$ matrix of the form $\begin{pmatrix} 0 & \mathrm{i} z \\ -\mathrm{i} z^* & 0 \end{pmatrix}$ has exact eigenvalues $\pm |z|$ and exact thermal spectral projector (at inverse temperature $\beta = 1/T$, recall $\Omega(\mathbf{k}) = \mathrm{i}\tanh(\tfrac{\beta}{2}\mathcal{H}(\mathbf{k}))$ so that $\langle\mathrm{i}\gamma_A^\mu\gamma_B^\nu\rangle$ gets the opposite sign to the off-diagonal element of $\mathcal{H}(\mathbf{k})$!):
$$
\varepsilon_0(\mathbf{k}) = \frac{|K|}{2}\,|\chi_b|\,|f(\mathbf{k})|,
\qquad
\varepsilon_c(\mathbf{k}) = \frac{|K|}{2}\,|\chi_0| \quad (c = x, y, z, \text{ completely flat!}).
$$
**Constructive check of the thermal covariance matrix:**
Because $\widehat{H}_{\mathrm{MF}} = \frac{1}{4}\sum_{\mathbf{k}} \tilde{\gamma}_{-\mathbf{k}}^T \mathcal{H}(\mathbf{k})\tilde{\gamma}_{\mathbf{k}} + E_{\mathrm{const}}$ with $\tilde{\gamma}_p \tilde{\gamma}_q$ normalized so $\{\tilde{\gamma}_{-\mathbf{k}}, \tilde{\gamma}_{\mathbf{k}}\} = 2\mathbb{1}$, a single mode pair $\frac{\mathrm{i}}{2}\varepsilon \gamma_A\gamma_B = \varepsilon(d^\dagger d - \frac{1}{2})$ (where $d = \frac{1}{2}(\gamma_A + \mathrm{i}\gamma_B)$, $\mathrm{i}\gamma_A\gamma_B = 2d^\dagger d - 1$) has thermal occupation $\langle d^\dagger d\rangle_\beta = \frac{1}{\mathrm{e}^{\beta\varepsilon} + 1}$, hence:
$$
\langle\mathrm{i}\gamma_A\gamma_B\rangle_\beta = 2\langle d^\dagger d\rangle_\beta - 1 = -\tanh\!\left(\frac{\beta\varepsilon}{2}\right).
$$
Let us check the $\beta \to \infty$ limit: for $\varepsilon > 0$, $\langle\mathrm{i}\gamma_A\gamma_B\rangle = -1$, minimizing $+\frac{1}{2}\varepsilon\langle\mathrm{i}\gamma_A\gamma_B\rangle = -\frac{1}{2}\varepsilon$!

### Step 1.4 — Exact Closed-Form Self-Consistency Map $\Phi(\chi_b, \chi_0)$ and Flat-Band Gauge Neutrality
Applying $\langle\mathrm{i}\gamma_A\gamma_B\rangle_\beta = -\tanh(\beta\varepsilon/2)$ to each of the four $2\times 2$ blocks immediately yields the **exact closed-form self-consistency map** $x \mapsto \Phi(x)$:

1. **Gauge-bond channel ($\chi_b^{\text{out}} = \mathrm{i}\langle\gamma_A^c\gamma_B^c\rangle$):** Each gauge dimer has coupling $\varepsilon_c^{\text{signed}} = \frac{|K|}{2}\chi_0$, so
   $$
   \Phi_{\beta, b}(\chi_b, \chi_0) = -\tanh\!\left(\frac{\beta|K|\chi_0}{4}\right)
   \xrightarrow{\beta \to \infty} -\operatorname{sgn}(\chi_0).
   $$
2. **Itinerant-matter channel ($\chi_0^{\text{out}} = \mathrm{i}\langle\gamma_A^0\gamma_B^0\rangle$):** Averaging the $C_3$-symmetric bond factor $\operatorname{Re}\bigl(\mathrm{e}^{+\mathrm{i}\mathbf{k}\cdot\boldsymbol{\delta}_c} f(\mathbf{k})/|f(\mathbf{k})|\bigr)$ over the three bonds ($c = x, y, z$) simplifies via $\sum_c \mathrm{e}^{+\mathrm{i}\mathbf{k}\cdot\boldsymbol{\delta}_c} = f^*(\mathbf{k})$, so $\frac{1}{3}\sum_c \frac{\mathrm{e}^{\mathrm{i}\mathbf{k}\cdot\boldsymbol{\delta}_c} f(\mathbf{k})}{|f(\mathbf{k})|} = \frac{|f(\mathbf{k})|}{3}$! Therefore,
   $$
   \Phi_{\beta, 0}(\chi_b, \chi_0)
   = -\frac{A_{\mathrm{uc}}}{3}\int_{\mathrm{BZ}}\frac{\mathrm{d}^2 k}{(2\pi)^2}\,|f(\mathbf{k})|\,\tanh\!\left(\frac{\beta|K|\chi_b|f(\mathbf{k})|}{4}\right)
   \xrightarrow{\beta \to \infty} -\bar{u}_0\,\operatorname{sgn}(\chi_b),
   $$
   where $A_{\mathrm{uc}} = \frac{\sqrt{3}}{2}$ normalizes the Brillouin-zone measure and
   $$
   \bar{u}_0 \equiv \frac{A_{\mathrm{uc}}}{3}\int_{\mathrm{BZ}}\frac{\mathrm{d}^2 k}{(2\pi)^2}\,|f(\mathbf{k})| = \frac{1}{3} W_3(1) \approx 0.5248657458506
   $$
   is Borwein's closed-form $3$-step uniform random-walk moment.
3. **Why $\lambda^* = 0$ exactly (Flat-Band Gauge Neutrality):** Because $\mathcal{H}(\mathbf{k})$ at $\lambda = 0$ is purely bipartite (off-diagonal between $A$ and $B$), every on-site covariance block vanishes identically ($\mathsf{V}_A = \mathsf{V}_B \equiv \mathbf{0} \implies \mathbf{g}_A = \mathbf{g}_B \equiv \mathbf{0}$). At $T = 0$, saturating $|\chi_b| = 1$ also exhausts the row-norm budget $\sum_r \Omega_{pr}^2 = 1$ on every gauge Majorana $\gamma_i^c$, forcing $\mathsf{V}_i \equiv \mathbf{0}$ algebraically. Consequently the concave quadratic dual dome $d_{\mathrm{quad}}(\lambda)$ achieves its unique global maximum at $\lambda^* = 0$.

---

## Lecture 2 — Fixed Points, Gauge Equivalence, and Exact Linear Stability

Setting $\Phi(x_*) = x_*$ yields **exactly three fixed points** for $\beta|K| > 4$ (and at $T = 0$, two fixed points plus the singular origin):

1. **$\mathrm{QSL}_+$ ($\chi_b^* > 0, \chi_0^* < 0$):** At $T = 0$, $x_+^* = (+1, -\bar{u}_0)$ with exact Kitaev thermodynamic energy density
   $$
   \frac{E_{\mathrm{MF}}(x_+^*)}{N} = +\frac{3}{8}|K|(+1)(-\bar{u}_0) = -\frac{|K|}{8} W_3(1) \approx -0.19682465\,|K|.
   $$
   At smooth $\beta|K| = 10$ ($T = 0.1|K|$), $x_+^* \approx (+0.860525, -0.518149)$ (32×32 midpoint BZ).
2. **$\mathrm{QSL}_-$ ($\chi_b^* < 0, \chi_0^* > 0$):** $x_-^* = -x_+^*$, with identical energy $E_{\mathrm{MF}}(x_-^*) = E_{\mathrm{MF}}(x_+^*)$.
3. **Trivial Saddle $(0, 0)$:** $x_0^* = (0, 0)$, where $\mathbf{A} \equiv \mathbf{0}$ and $E_{\mathrm{MF}}(0, 0) = 0$.

### Exact $\mathbb{Z}_2$ Sublattice Gauge Symmetry: Why $\mathrm{QSL}_+ \cong \mathrm{QSL}_-$ Are One Physical Phase
Consider the unitary transformation flipping all four Majoranas on sublattice $A$:
$$
U_A : \quad \gamma_{A,\mathbf{r}}^\mu \longmapsto -\gamma_{A,\mathbf{r}}^\mu, \qquad \gamma_{B,\mathbf{r}}^\mu \longmapsto +\gamma_{B,\mathbf{r}}^\mu \qquad (\forall \mu \in \{0,x,y,z\}).
$$
Because every local parity $D_j = \gamma_j^x\gamma_j^y\gamma_j^z\gamma_j^0$ is quartic on a single site ($U_A D_j U_A^\dagger = (-1)^4 D_j = D_j$) and every physical spin operator $\hat{O}_j^a = \frac{\mathrm{i}}{2}\gamma_j^a\gamma_j^0$ is bilinear on a single site ($U_A \hat{O}_j^a U_A^\dagger = (-1)^2 \hat{O}_j^a = \hat{O}_j^a$), **$U_A$ is an exact local $\mathbb{Z}_2$ gauge symmetry of the spin model** (it even commutes with any uniform or staggered Zeeman field $-\sum_j \mathbf{h}_j\cdot\hat{\mathbf{O}}_j$!). On inter-sublattice bond covariances, however, $U_A$ flips the sign:
$$
(\chi_b, \chi_0) \longmapsto (-\chi_b, -\chi_0).
$$
Thus $\mathrm{QSL}_+$ and $\mathrm{QSL}_-$ carry identical energy, identical zero-flux hexagonal plaquette $\mathcal{W}_p = \prod_{b \in \partial p} \chi_b = (\pm 1)^6 = +1$, and identical matter dispersion $\varepsilon_0(\mathbf{k}) = \frac{1}{2}|K||\chi_b||f(\mathbf{k})|$. **Restricting initial seeds to $\chi_b > 0$ mods out this $\mathbb{Z}_2$ gauge redundancy, but does *not* restrict the energy sign $\chi_0\chi_b$**: it leaves both the attractive negative-energy quadrant ($\chi_0 < 0 \implies \chi_0\chi_b < 0$) and the repulsive positive-energy quadrant ($\chi_0 > 0 \implies \chi_0\chi_b > 0$).

### Exact Jacobian Linearization $J_\Phi(x)$
Differentiating $\Phi_\beta(\chi_b, \chi_0)$ directly gives the exact $2\times 2$ purely off-diagonal Jacobian at any point $(\chi_b, \chi_0)$:
$$
J_\Phi(\chi_b, \chi_0) =
\begin{pmatrix}
0 & -\frac{\beta|K|}{4}\operatorname{sech}^2\!\bigl(\frac{\beta|K|\chi_0}{4}\bigr) \\[6pt]
-\frac{\beta|K|}{4}\cdot \frac{A_{\mathrm{uc}}}{3}\!\int_{\mathrm{BZ}}\!\frac{\mathrm{d}^2 k}{(2\pi)^2}\,|f(\mathbf{k})|^2 \operatorname{sech}^2\!\bigl(\frac{\beta|K|\chi_b|f(\mathbf{k})|}{4}\bigr) & 0
\end{pmatrix}.
$$
Evaluating at the trivial saddle $(0, 0)$ uses the exact Parseval identity $\frac{A_{\mathrm{uc}}}{3}\int_{\mathrm{BZ}}\frac{\mathrm{d}^2 k}{(2\pi)^2}|f(\mathbf{k})|^2 = \frac{1}{3}(1^2 + 1^2 + 1^2) = 1$! Therefore, with **zero approximation**:
$$
J_\Phi(0, 0) = -\frac{\beta|K|}{4}\begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix},
\qquad
\operatorname{spec}\bigl(J_\Phi(0, 0)\bigr) = \left\{\,+\frac{\beta|K|}{4},\; -\frac{\beta|K|}{4}\,\right\}.
$$
Look at the two orthogonal eigenvectors of $J_\Phi(0, 0)$:
- **Attractive QSL eigenvector $v_+ = \frac{1}{\sqrt{2}}(1, -1)^T$ (along $\chi_0 = -\chi_b$, $\chi_0\chi_b < 0$):** eigenvalue $\lambda_+ = +\frac{\beta|K|}{4}$. For $\beta|K| > 4$ (e.g., $\beta|K| = 10 \implies \lambda_+ = +2.5 > +1$), the saddle **exponentially repels** toward $\mathrm{QSL}_\pm$.
- **Repulsive anti-QSL / sloshing eigenvector $v_- = \frac{1}{\sqrt{2}}(1, +1)^T$ (along $\chi_0 = +\chi_b$, $\chi_0\chi_b > 0$):** eigenvalue $\lambda_- = -\frac{\beta|K|}{4}$. For $\beta|K| = 10$, $\lambda_- = -2.5 < -1$: an **oscillatory unstable mode** that flips sign at every single Picard step!

At the QSL minimum $x_+^* \approx (0.8605, -0.5181)$ ($\beta|K| = 10$), $\operatorname{sech}^2(2.5 \times 0.5181) \approx 0.259$ and the BZ integral evaluates to $\approx 0.044$, so $\rho(J_\Phi(x_+^*)) = 2.5\sqrt{0.259 \times 0.044} \approx 0.267 \ll 1$: the QSL fixed points are strongly contracting!

---

## Lecture 3 — Constructive Analysis of the Four Fixed-Point Algorithms

We now analyze four standard solvers applied to the *exact same* map $\Phi$, proving analytically why they exhibit radically different global behavior.

### 3.1 Plain Picard ($x_{k+1} = \Phi(x_k)$) — Theorem 1 (Bipartite Anti-Monotone Sloshing 2-Cycle)
Near any $C^1$ fixed point $x_*$, Ostrowski's theorem guarantees local convergence whenever $\rho(J_\Phi(x_*)) < 1$ and instability when $\rho(J_\Phi(x_*)) > 1$. Globally, however, Plain Picard suffers a catastrophic structural failure on all positive-energy initializations:

> **Theorem 1 (Exact Attracting Period-2 Limit Cycle on $Q_{\mathrm{I}} \leftrightarrow Q_{\mathrm{III}}$).**  
> For every $\beta|K| > 4$ (and in the $T \to 0$ limit), Plain Picard $x_{k+1} = \Phi(x_k)$ leaves the union of repulsive quadrants $Q_{\mathrm{I}} \cup Q_{\mathrm{III}} = \{\chi_0\chi_b > 0\}$ strictly invariant: every seed in $Q_{\mathrm{I}}$ maps into $Q_{\mathrm{III}}$ on odd steps and back into $Q_{\mathrm{I}}$ on even steps, converging monotonically to a **nonlinearly stable attracting period-2 limit cycle** $x_{\mathrm{trap}} \leftrightarrow -x_{\mathrm{trap}}$ with $x_{\mathrm{trap}} = (+\chi_b^*, +\bar{u}_\beta^*) \in Q_{\mathrm{I}}$ ($\chi_b^* = +1, \bar{u}_0$ at $T = 0$).

**Constructive Proof.** Because $\tanh$ and $F_\beta$ are odd and strictly increasing on $(0, \infty)$:
1. If $(\chi_b, \chi_0) \in Q_{\mathrm{I}}$ ($\chi_b > 0, \chi_0 > 0$), then $\Phi_b = -\tanh(\frac{\beta|K|}{4}\chi_0) < 0$ and $\Phi_0 = -F_\beta(\chi_b) < 0$, so $\Phi(Q_{\mathrm{I}}) \subset Q_{\mathrm{III}}$. By oddness $\Phi(-x) = -\Phi(x)$, $\Phi(Q_{\mathrm{III}}) \subset Q_{\mathrm{I}}$. Thus **no orbit starting in $Q_{\mathrm{I}}$ can ever enter $Q_{\mathrm{II}}$ or $Q_{\mathrm{IV}}$**.
2. Consider the two-step map $\Psi \equiv \Phi \circ \Phi$ on $Q_{\mathrm{I}}$:
   $$
   \Psi(\chi_b, \chi_0) = \Bigl(\tanh\!\bigl(\tfrac{\beta|K|}{4} F_\beta(\chi_b)\bigr),\; F_\beta\!\bigl(\tanh(\tfrac{\beta|K|}{4}\chi_0)\bigr)\Bigr).
   $$
   Notice that $\Psi$ **decouples the two coordinates completely** and is strictly increasing and concave on $(0, \infty)$ in each coordinate! Because $\Psi_b'(0) = \Psi_0'(0) = (\frac{\beta|K|}{4})^2 > 1$ for $\beta|K| > 4$ and $\Psi$ is bounded above by $(1, \bar{u}_0)$, each 1D map has a unique globally attracting positive fixed point $(\chi_b^*, |\chi_0^*|)$ inside $Q_{\mathrm{I}}$!
3. At $x_{\mathrm{trap}} = (+\chi_b^*, |\chi_0^*|)$, $\Phi(x_{\mathrm{trap}}) = -x_{\mathrm{trap}} \in Q_{\mathrm{III}}$ and $\Phi(-x_{\mathrm{trap}}) = +x_{\mathrm{trap}}$, with two-step Jacobian eigenvalues $\mu_2 = \rho(J_\Phi(x_+^*))^2 \approx 0.071 \ll 1$ at $\beta|K| = 10$ (and $\mu_2 = 0$ at $T = 0$). $\square$

**Physical intuition (universal Hartree–Fock / spinon "sloshing"):** Whenever two distinct channels couple off-diagonally with an indefinite quadratic energy $+u v$ (Kitaev gauge $\times$ matter, bipartite AFM sublattices $m_A \leftrightarrow m_B$, or Hartree–Fock exchange), an unmixed update simultaneously flips both channels across zero, locking into a self-reinforcing ping-pong oscillation.

---

### 3.2 Damped Picard ($x_{k+1} = (1-\alpha)x_k + \alpha\Phi(x_k)$) — Theorem 2 & Proposition 3

Replacing $\Phi$ with the damped map $\Phi_\alpha(x) \equiv (1-\alpha)x + \alpha\Phi(x)$ ($\alpha \in (0, 1)$) transforms every Jacobian eigenvalue linearly:
$$
\mu(\lambda) = 1 - \alpha + \alpha\lambda.
$$

> **Theorem 2 (Selective Stabilization of Oscillatory Modes with Exact Saddle Repulsion).**  
> 1. *Any mode with $\operatorname{Re}\lambda < 1$* (in particular every negative sloshing eigenvalue $\lambda < -1$) is pulled strictly inside the stability unit disc $|\mu(\lambda)| < 1$ whenever
>    $$
>    0 < \alpha < \frac{2(1 - \operatorname{Re}\lambda)}{|1 - \lambda|^2}.
>    $$
> 2. *No unstable saddle mode with $\operatorname{Re}\lambda > 1$* can **ever** be stabilized by any $\alpha \in (0, 1]$: $\operatorname{Re}\mu(\lambda) = 1 + \alpha(\operatorname{Re}\lambda - 1) > 1 \implies |\mu(\lambda)| > 1$.

**Constructive application at $\beta|K| = 10$:** At the saddle $(0, 0)$, $\lambda_- = -2.5$ requires $\alpha < \frac{2(1+2.5)}{(3.5)^2} = \frac{4}{7} \approx 0.5714$. Choosing $\alpha = 0.5 < 4/7$ maps:
$$
\mu(\lambda_-) = 0.5 + 0.5(-2.5) = -0.75 \quad (|\mu| < 1 \text{ — sloshing damped!}),
\qquad
\mu(\lambda_+) = 0.5 + 0.5(+2.5) = +1.75 \quad (|\mu| > 1 \text{ — saddle strictly repelling!}).
$$
Therefore, at smooth $\beta = 10$, **every generic seed** (`115,200/115,200` on our dense pixel grid!) escapes $(0, 0)$ and converges to $\mathrm{QSL}_\pm$ with **zero saddle capture and zero limit cycles**! Only a single smooth 1D curve of measure zero—the stable manifold $W^s(0, 0)$ inside $Q_{\mathrm{I}}$—separates the seeds that peel down into $\mathrm{QSL}_+$ from those that peel left across $\chi_b = 0$ into the $\mathbb{Z}_2$ twin $\mathrm{QSL}_-$. The price is slower linear convergence (median $34$ steps vs. $8$–$9$ for quasi-Newton).

> **Proposition 3 (Exact Analytical Trapping Rectangle of Damped Picard at Discontinuous $T = 0$).**  
> At exact $T = 0$ where $\Phi_{T=0}(\chi_b, \chi_0) = (-\operatorname{sgn}\chi_0, -\bar{u}_0\operatorname{sgn}\chi_b)$, Damped Picard ($\alpha \in (0, 1)$) maps a point $(\chi_b, \chi_0) \in Q_{\mathrm{I}}$ into $Q_{\mathrm{III}}$ on step 1 if and only if
> $$
> (1-\alpha)\chi_b - \alpha < 0 \quad\text{and}\quad (1-\alpha)\chi_0 - \alpha\bar{u}_0 < 0
> \;\Longleftrightarrow\;
> \chi_b < \frac{\alpha}{1-\alpha},\quad \chi_0 < \frac{\alpha}{1-\alpha}\,\bar{u}_0.
> $$
> Every seed inside this exact rectangle contracts at geometric rate $(1-\alpha)^2$ onto a **shrunken period-2 cycle**
> $$
> x_{\mathrm{cycle},\alpha} = \pm\frac{\alpha}{2-\alpha}\,(1,\; \bar{u}_0).
> $$
> For $\alpha = 0.5$, $\frac{\alpha}{1-\alpha} = 1$, so the exact trapping region inside $(0, 1]\times(0, 1]$ is the **horizontal rectangle $(0, 1) \times (0, \bar{u}_0)$** (exact area fraction $\bar{u}_0 = 52.49\%$ of $Q_{\mathrm{I}}$, matching our 115,200-seed pixel count $30{,}114/57{,}600 = 52.28\%$), while every seed above $\chi_0 > \bar{u}_0$ jumps into $\mathrm{QSL}_-$ on the very first step!

**Constructive Verification of $x_{\mathrm{cycle},\alpha}$:** Setting $\Phi_\alpha(+x) = -x$ for $x \in Q_{\mathrm{I}}$ gives $(1-\alpha)x - \alpha(1, \bar{u}_0) = -x \implies (2-\alpha)x = \alpha(1, \bar{u}_0) \implies x = \frac{\alpha}{2-\alpha}(1, \bar{u}_0)$. Because $\Phi_{T=0}$ is locally constant inside $Q_{\mathrm{I}}$ and $Q_{\mathrm{III}}$, the two-step map $\Phi_\alpha^2(x) = (1-\alpha)^2 x + \alpha(1-\alpha)(1, \bar{u}_0)$ is a linear contraction with factor $(1-\alpha)^2 < 1$ preserving the rectangle! $\square$

---

### 3.3 DIIS / Anderson Acceleration ($m$-Step KKT Subspace) — Fast, Energy-Blind, and Vortex-Fractal

Given the last $m$ iterates $\{x_j\}_{j=1}^m$ and residuals $r_j \equiv \Phi(x_j) - x_j$, Pulay's DIIS / Anderson acceleration forms the affine combination $x_{\mathrm{opt}} = \sum_{j=1}^m c_j x_j$ ($\sum_j c_j = 1$) minimizing the linearized squared residual norm:
$$
\min_{c \in \mathbb{R}^m}\;\frac{1}{2}\left\|\sum_{j=1}^m c_j r_j\right\|_2^2 + \frac{\varepsilon_{\mathrm{reg}}}{2}\sum_{j=1}^m d_j c_j^2
\quad\text{subject to}\quad \sum_{j=1}^m c_j = 1.
$$
Introducing a scalar Lagrange multiplier $\nu$ yields the $(m+1)\times(m+1)$ symmetric KKT linear system with Gram matrix $\Omega_{pq} = \langle r_p, r_q\rangle + \varepsilon_{\mathrm{reg}}\delta_{pq}\max(\|r_p\|_2^2, 10^{-14})$:
$$
\begin{pmatrix}
\Omega & -\mathbf{1} \\
-\mathbf{1}^T & 0
\end{pmatrix}
\begin{pmatrix} c \\ \nu \end{pmatrix}
=
\begin{pmatrix} \mathbf{0} \\ -1 \end{pmatrix},
\qquad
x_{k+1} = \sum_{j=1}^m c_j\bigl(x_j + \beta_{\mathrm{mix}}\,r_j\bigr).
$$
**Why DIIS beats Picard in speed—yet captures unstable saddles and creates fractal boundaries:**
1. Near any smooth root $x_*$ where $J_R(x_*) = J_\Phi(x_*) - \mathbb{1}$ is **invertible** (whether minimum, maximum, or saddle!), Anderson/DIIS is mathematically equivalent to a multi-secant quasi-Newton root-finder on $R(x) = 0$. At $(0, 0)$, $\operatorname{spec}(J_R(0,0)) = \{+1.5, -3.5\}$ has **no zero eigenvalue**—so to DIIS, the unstable high-energy saddle $(0, 0)$ is an **equally valid, superlinearly attracting root**!
2. On our $115{,}200$-seed smooth $\beta = 10$ grid ($m = 3$, $\beta_{\mathrm{mix}} = 0.5$), DIIS cuts median iterations by $>4\times$ (from $34$ to $8$ steps), **but captures $66.9\%$ of Quadrant I AND $4.3\%$ of negative-energy Quadrant IV near the origin directly onto the unstable saddle $(0, 0)$**!
3. Because the nonlinear weights $c_j(x_k)$ diverge near collinear residual triples ($\det\Omega \to 0$), the map $x_k \mapsto x_{k+1}$ develops non-invertible folding and **swirling fractal basin filaments** (`5,587` Q1 pixel-boundary transitions vs. `385` for Damped Picard!).

---

### 3.4 Good Broyden (Rank-1 Quasi-Newton Update) — Secant Geometry & Multi-Petaled Newton Fractals

Good Broyden maintains an explicit approximation $H_k \approx [J_R(x_k)]^{-1}$ (initialized as $H_0 = -\alpha\mathbb{1}$) and proposes the quasi-Newton step $x_{k+1} = x_k - H_k r_k$. Letting $s_k = x_{k} - x_{k-1}$ and $y_k = r_k - r_{k-1}$, Broyden's rank-1 update solves the exact minimum-Frobenius-norm inverse-secant problem
$$
\min_{H}\;\|H - H_k\|_F^2 \quad\text{subject to}\quad H y_k = s_k
\quad\Longrightarrow\quad
H_{k+1} = H_k + \frac{(s_k - H_k y_k)\,s_k^T H_k}{s_k^T H_k y_k}
$$
(via the Sherman–Morrison formula applied to Good Broyden's forward Jacobian update $B_{k+1} = B_k + \frac{(y_k - B_k s_k)s_k^T}{s_k^T s_k}$, falling back to $H_{k+1} = -\alpha\mathbb{1}$ if $|s_k^T H_k y_k|$ is singular).

Like DIIS, Good Broyden solves $R(x) = 0$ superlinearly (median $9$ steps at $\beta = 10$, $2$ steps at $T = 0$) and is **energy-blind** at $(0, 0)$:
- At smooth $\beta = 10$, it captures **$38.3\%$ of Quadrant I** and **$3.0\%$ of Quadrant IV** onto the unstable saddle $(0, 0)$, forming a striking **multi-petaled Newton-fractal flower** around $(0,0)$ and along the separatrix (`5,316` Q1 boundary transitions).
- At discontinuous $T = 0$, the piecewise-constant $\operatorname{sgn}$ jump interacts with rational rank-1 secant projections to carve **self-similar sawtooth triangles** along the diagonal, escaping $80.2\%$ of Quadrant I (vs. $64.5\%$ for DIIS and $47.7\%$ for Damped Picard).

---

## Lecture 4 — Zero-Interpolation Pixel-Exact Basin Atlas (`115,200` Exact Trajectories per Solver)

Because quasi-Newton basin boundaries are genuinely fractal/discontinuous, **interpolating contours from sparse grids would falsely impose continuity**. In a $2$-parameter slice, evaluating every single pixel independently (`240 × 480 = 115,200` exact trajectories per solver) requires $< 2$ seconds in vectorized NumPy and yields an assumption-free basin atlas:

| Regime | Solver | Q4 ($\chi_0 < 0$, `57,600`) | Q1 ($\chi_0 > 0$, `57,600`) | Median Steps | Boundary Edges (Q4 / Q1) |
| :--- | :--- | :--- | :--- | :---: | :---: |
| **Smooth $\beta = 10$** | Plain Picard ($\alpha=1.0$) | `100.0%` QSL$_+$ | `100.0%` period-2 trap | `10.0` | `0` / `0` |
| | Damped Picard ($\alpha=0.5$) | `100.0%` QSL$_+$ | `32.5%` QSL$_+$, `67.5%` QSL$_-$, **`0%` saddle** | `34.0` | `0` / `385` (1D curve) |
| | DIIS ($m=3$, $\beta=0.5$) | `94.3%` QSL$_+$, **`4.3%` saddle**, `1.4%` QSL$_-$ | `15.4%` QSL$_+$, `17.7%` QSL$_-$, **`66.9%` saddle** | `8.0` | `975` / `5,587` (vortex fractal) |
| | Good Broyden ($\alpha=0.5$) | `95.2%` QSL$_+$, **`3.0%` saddle**, `1.8%` QSL$_-$ | `20.6%` QSL$_+$, `41.2%` QSL$_-$, **`38.3%` saddle** | `9.0` | `928` / `5,316` (petal fractal) |
| **Exact $T = 0$** | Plain Picard ($\alpha=1.0$) | `100.0%` QSL$_+$ | `100.0%` period-2 trap | `1.0` | `0` / `0` |
| | Damped Picard ($\alpha=0.5$) | `100.0%` QSL$_+$ | `0.2%` QSL$_+$, `47.5%` QSL$_-$, **`52.3%` rect. trap** | `27.0` | `0` / `366` (line $\chi_0=\bar{u}_0$) |
| | DIIS ($m=3$, $\beta=0.5$) | `100.0%` QSL$_+$ | `7.3%` QSL$_+$, `57.2%` QSL$_-$, `35.5%` trap | `2.0` | `0` / `706` |
| | Good Broyden ($\alpha=0.5$) | `100.0%` QSL$_+$ | `16.1%` QSL$_+$, `64.1%` QSL$_-$, `19.8%` trap | `2.0` | `0` / `1,158` (sawtooth) |

**Operational lesson for large-cluster sc-MFT:** Notice that **even inside the negative-energy Quadrant IV ($\chi_0\chi_b < 0$)**, starting DIIS or Broyden from small-amplitude seeds near $(0, 0)$ can land directly on the unstable trivial saddle! A reliable production pipeline therefore pairs **damped Picard warm-up** (to escape saddles and enter an attractive valley) with **DIIS/Broyden polish** (to achieve $10^{-12}$ convergence rapidly), audited by multi-seed energy comparison and Four-Gate certificates.

---

## Lecture 5 — Turning on a Weak Uniform $[111]$ Magnetic Field ($h > 0$): Bifurcation & Visualization Protocol

Now break integrability by adding a uniform Zeeman field $\mathbf{h} = h\,\hat{\mathbf{n}}_{[111]}$ ($h > 0$, spin-$\tfrac{1}{2}$ units) and relax the **full** coupled Bloch equations $(\chi_b, \chi_0, \chi_{0b}, \chi_{b0}, m, g;\,\lambda)$ starting from the same 2D initial-seed plane $(\chi_b, \chi_0)$ with uniform initial $\boldsymbol{\lambda}_0 = \mathbf{0}, \mathbf{m}_0 = \mathbf{0}$.

### Exact Structural Changes at Weak Field $h > 0$
1. **$\mathbb{Z}_2$ sublattice symmetry survives intact ($\mathrm{QSL}_+ \cong \mathrm{QSL}_-$ with a *unique* $\lambda^*(h)$):** Because the Zeeman and Lagrange terms are strictly on-site bilinears, $U_A$ commutes with $\widehat{H}_\lambda$. Consequently $\mathrm{QSL}_+$ and $\mathrm{QSL}_-$ remain an exact degenerate gauge pair sharing the **exact same** magnetization $|\mathbf{m}^*(h)|$, energy, and **unique** converged Lagrange multiplier $|\boldsymbol{\lambda}_{\mathrm{QSL}}^*(h)|$!
2. **The origin $(0, 0)$ bifurcates from an unstable saddle into the locally stable Polarized phase (`POL`) with *nonunique* $\boldsymbol{\lambda}$:** At $\chi_b = \chi_0 = 0$, the spins align completely with the field ($|\mathbf{m}| = \tfrac{1}{2}$, $E_{\mathrm{POL}}/N = -\tfrac{1}{8}|K| - \tfrac{1}{2}h$). Because `POL` is a gapped atomic product state with effective Weiss field $h_{\mathrm{eff}} > 0$, it becomes a **locally stable metastable minimum** for $0 < h < h_c^{\mathrm{unproj}} \approx 0.166|K|$ (and the global ground state for $h > h_c^{\mathrm{unproj}}$). Furthermore, by the single-spin feasibility-ball theorem, **every** $\boldsymbol{\lambda}$ inside the open ball $|\boldsymbol{\lambda} + \mathbf{h}_{\mathrm{eff}}| < |\mathbf{h}_{\mathrm{eff}}|$ selects the exact same `POL` state with $\mathbf{g} = \mathbf{0}$—so unlike $\mathrm{QSL}$, `POL` exhibits **multiplier nonuniqueness**!
3. **Emergence of a $\mathbb{Z}_2$ pair of mountain-pass barrier saddles ($\mathrm{Saddle}_\pm$):** Because $(0, 0)$ is now a local minimum surrounded by two lower-energy $\mathrm{QSL}_\pm$ minima, Morse / Mountain-Pass geometry requires a pair of unstable transition-state saddles $\mathrm{Saddle}_\pm$ between `POL` and $\mathrm{QSL}_\pm$!

### Verified Production Slice at $h = 0.12|K|$ (`209` Full-Bloch Seeds, Uniform $\boldsymbol{\lambda}_0 = \mathbf{0}, \mathbf{m}_0 = \mathbf{0}$)
Running the full production `kitaev-mf` solver (`6×6` BZ, $T = 0$, `weak_field_h012_{picard,diis}.dat`) directly confirms every prediction:

| Converged Fixed Point at $h = 0.12|K|$ | $(\chi_b^*, \chi_0^*)$ | $|\mathbf{m}^*|$ (spin-$\tfrac{1}{2}$) | $|\boldsymbol{\lambda}^*|$ (spin-$\tfrac{1}{2}$) | $E/N$ ($|K|$) | Damped Picard (`209` seeds) | DIIS (`209` seeds) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **$\mathrm{QSL}_+$ / $\mathrm{QSL}_-$ (Global min.)** | $(\pm 0.965, \mp 0.514)$ | `0.0974` | **Unique `0.206583`** ($\pm 10^{-7}$) | `-0.20249` | `126` + `72` = **`198`** | `105` + `48` = **`153`** |
| **`POL` (Metastable min.)** | $(0, 0)$ | `0.5000` | **Nonunique ball `[0, 0.353]`** | `-0.18500` | `1` (exact origin) | `3` |
| **$\mathrm{Saddle}_\pm$ (Mountain-pass barrier)** | $(\pm 0.338, \mp 0.235)$ | `0.4486` | **Unique `0.353438`** ($\pm 10^{-7}$) | `-0.18425` (barrier!) | **`0`** (repelled!) | **`53` (`25.4%`!)** |
| **Unconverged (at $\chi_b = 0$ edge)** | — | — | — | — | `10` | `0` |

### How to Visualize Non-Integrable Weak-Field Relaxation Cleanly in 2D Images
To display weak-field ($h > 0$) relaxation without losing clarity in higher dimensions:
1. **Fix a canonical initial slice** in the $(\chi_b, \chi_0)$ plane (e.g., uniform $\boldsymbol{\lambda}_0 = \mathbf{0}$, $\mathbf{m}_0 = \mathbf{0}$, $\chi_{0b} = 0$, letting all $5\text{--}6 + 1$ parameters relax freely during iteration).
2. **Color each initial pixel by its gauge-invariant converged attractor** (Teal = $\mathrm{QSL}_+$, Navy = $\mathrm{QSL}_-$, Plum = `POL`, Gold-Orange = mountain-pass `Saddle±`, Crimson = unconverged) and mark the converged fixed points directly on the $(\chi_b, \chi_0)$ projection.
3. **Pair with a side-by-side converged $|\boldsymbol{\lambda}^*|$ / $|\mathbf{m}^*|$ readout panel (or scatter histogram):** This immediately exposes the striking KKT contrast between **sharp single-valued plateaus** at $\mathrm{QSL}_\pm$ ($|\boldsymbol{\lambda}^*| = 0.2066$) and $\mathrm{Saddle}_\pm$ ($|\boldsymbol{\lambda}^*| = 0.3534$) versus the **broad nonunique feasibility band** on `POL` ($|\boldsymbol{\lambda}^*| \in [0, 0.353]$).
