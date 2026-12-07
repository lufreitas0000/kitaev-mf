# Independent continuum-integral and error-budget audit — 2 December 2026

The new elliptic integration and its stated algebraic response constants agree with an independent two-angle integration of the original random-walk geometry. This supports their numerical evaluation. It does not independently prove the mean-field linearization or establish a thermodynamic physical susceptibility deficit from the comparison with one eighteen-site exact result.

## Candidate and reference construction

Candidate: `3439378d4738b66efa8f0056cd83353951ccb31b`, PR #41; isolated branch `audit/exact-pt-20261202`. No production source, scientific thresholds, owner worktrees or ledgers were changed.

The audit's `continuum_probe.py` does not call the production elliptic DOS or its integration function for the reference. Rotational invariance reduces the sum of three random unit steps to a fixed unit vector plus a two-step resultant: `r=2 cos(u)`, `0<=u<=pi/2`, with relative angle `0<=theta<=pi` and measure `2 du dtheta/pi^2`. Their combined length is `x=sqrt(1+r^2+2r cos(theta))`.

The probe splits the domain at the zero-length corner u=pi/3, theta=pi, squares the distances from that corner, and uses two-dimensional Gauss–Legendre quadrature. It computes W3=<x>, v=W3/3, I0=<1/(x+v)> and the stated bubble kernel directly. It then evaluates the candidate's stated algebraic formulas for chi, multiplier slope and cubic coefficient from these independently integrated quantities. Orders 32, 64, 128, 256 and 512 are preserved, including the floating-point fluctuation between higher orders.

## Numerical result

| Quantity | Independent order-512 value | Absolute difference from candidate |
| --- | --- | --- |
| W3(1) | 1.5745972375518966 | 2.89e-15 against 80-digit Gamma evaluation |
| I0(v) | 0.5449782599216140 | 1.00e-15 |
| Stated auxiliary per-site Pauli chi | 0.7536203134314763 | 2.11e-15 |
| Stated two-site multiplier norm / h | 2.2375658014969364 | 2.23e-15 |
| Stated canonical [111] cubic coefficient | 10.641799801488139 | 8.18e-14 |

The direct measure normalizes to one to floating-point precision. The largest quadrature order is not assumed to be monotonically more accurate: order 256 happens to lie closer to the candidate than order 512. No interval-certified 15-digit error bound is claimed by this replay.

The separate 80-digit evaluation of the Gamma expression is

`W3(1)=1.57459723755189365749469218307651969022166618075851917019369309830183118059...`.

The existing elliptic-normalization/constant and Hellmann–Feynman finite-difference tests are recorded in `continuum_targeted_pytest.txt`. Their numerical success supports the tested implementation and finite-field Gaussian response, rather than a universal analytical proof.

Selected test result: two passed, three deselected in 2.39 seconds, unchanged candidate tests.

## Primary-source check

The supporting primary source inspected is [Borwein, Nuyens, Straub and Wan, Some arithmetic properties of short random walk integrals](https://arminstraub.com/downloads/pub/walks.pdf), Eq. (2). The [author's publication record](https://arminstraub.com/pub/walks) identifies it as The Ramanujan Journal 26 (2011), 109–132, DOI [10.1007/s11139-011-9325-y](https://doi.org/10.1007/s11139-011-9325-y). The Gamma expression used by the code is equivalent to its Eq. (2) after the standard Gamma reflection identity.

The candidate note's “2012, Theorem 4.2” should be replaced by a precise supporting citation or clarified to identify a different source. The checked 2011 preprint directly supplies the needed formula. This is a citation recommendation; the numerical constant is supported.

## What the physical comparison does and does not establish

The candidate now explicitly distinguishes per-site Pauli response from the old J=0.03, z-field, per-cell benchmark. That is an improvement over the earlier handoff gap. Its error-budget table also identifies the continuum mean-field coefficient and the finite exact geometries. The resulting N=18-to-continuum ratio near 4.436 is a valid arithmetic contrast between those stated calculations.

However, section 3.1 says that internal Gaussian finite-difference agreement proves the entire 4.44-fold deficit is a genuine physical approximation error of flat-gauge-dimer scMFT. Those checks establish consistency within the Gaussian model; they do not bound the physical finite-volume susceptibility correction or isolate a unique causal mechanism. The compared quantities still have different volume/boundary limits: chi_MF(infinite mesh) and chi_exact(periodic 3x3 torus).

To partition that contrast into approximation and finite-volume contributions, obtain either a matched mean-field calculation on the same finite graph and compatible sectors/preparation, or a controlled physical exact-response thermodynamic limit. Explicitly separate operator normalization, volume/sectors, solver errors and Gaussian-model assumptions. Evidence for the elliptic integral cannot supply the missing physical finite-volume error budget. A claim that the flat gauge-dimer scale alone explains the ratio additionally needs a mechanism-discriminating comparison, beyond observing both scales.

Recommended current wording: a reproducible finite-torus-versus-continuum contrast that motivates a matched approximation-error analysis. Preserve the approximate 4.436 ratio, but qualify its attribution until the missing comparison is supplied. The existing #30 and the comparison contract in #14 already own this question; no duplicate issue is needed. The physical third-order mass remains separately pending under X-05.

## Limits and ownership

Warrant: `numeric_oracle` for the quadrature/implementation comparison and live primary-source verification for the Gamma formula and citation. The full derivation from the self-consistent covariance equations, numerical uniqueness/stability of the saddle and the physical bulk susceptibility are not independently proved here. This pass does not revise the prior cubic-Wick note finding in #38; that issue concerns a different restricted factorization and was not used to reject this production integral.

Runs used the branch's uv Python 3.12 environment, NumPy 2.5.5, SciPy 1.18.1 and mpmath, one BLAS thread and the workspace namespace sandbox. Outputs are preserved in `continuum_evidence.json`. The previous compression snapshot applies to unchanged production source. No full literature-vault, formal-proof or release-lineage clearance is implied.

Agent owns the scoped receipt and later independent verification. Constructive owner owns citation, exposition and matched-comparison work. PI action: none for these recommendations.
