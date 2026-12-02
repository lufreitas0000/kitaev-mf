# Independent on-site KKT linear-response audit — 2 December 2026

The proposed reduced auxiliary response agrees with an independently assembled full on-site covariance/gauge Jacobian on the tested non-Dirac meshes. This verifies a previously unchecked bridge between the numerical mean-field equations and the reduced integral formula. It does not validate every zero-mode mesh or prove physical-spin response equivalence.

## Candidate and mathematical contract

Candidate `3439378d4738b66efa8f0056cd83353951ccb31b`, PR #41, isolated on `audit/exact-pt-20261202`. The model is pure K<0 Kitaev with a two-site translation cell, zero field, uniform flux-free Gaussian background and a square discrete Brillouin-zone mesh. Every independent skew on-site covariance component is allowed on both sublattices: twelve variables, plus six independent gauge multipliers. Three uniform Cartesian field sources are solved separately.

The reference uses the existing production Bloch-Hamiltonian builder, so it is conditional on that representation. It does not use the new reduced response equations, production spectral-projector/correlator routines or the nonlinear solver to compute its solution. The reduced function `evaluate_discrete_mesh_analytic` is called only after the full Jacobian solve for comparison.

At the unperturbed Hamiltonian, NumPy diagonalization gives eigenvalues e_i and eigenvectors. The occupied projector is `P=2 Theta(-H)`. Its derivative is computed in the eigenbasis using the divided differences `(f(e_i)-f(e_j))/(e_i-e_j)`, with zero entries within equally occupied subspaces. All tested meshes have a nonzero finite single-particle gap, so no zero-mode derivative prescription is required.

The probe constructs each Hamiltonian variation from one of the eighteen independent on-site/multiplier coordinates, integrates the resulting projector derivative directly, and forms the eighteen residual equations: twelve covariance fixed-point equations and six gauge constraints. It solves this full system for the three field sources. Isotropy, equal-sublattice response and the proposed multiplier relation are not imposed.

## Result

| Mesh | K | Solved diagonal per-site susceptibility | Largest tensor discrepancy from reduced formula |
| --- | --- | --- | --- |
| 17x17 | -1.0 | 0.753366082746945 | 1.45e-15 |
| 25x25 | -1.0 | 0.753488146670897 | 2.23e-16 |
| 17x17 | -0.7 | 1.076237261067062 | 2.45e-15 |
| 17x17 | -1.3 | 0.579512371343806 | 2.67e-15 |

The off-diagonal spin responses vanish to numerical resolution. The complete multiplier-response tensors agree with the proposed slope on both sublattices within 1.56e-15. The varied K cases also exercise the stated inverse-coupling susceptibility scaling without fitting it.

The Jacobians have condition numbers between 6.34 and 9.18, with smallest singular value above 0.33. Linear-system residual norms are below 6.0e-16. Gauge residuals vanish to the recorded precision. These are well-conditioned finite numerical solves, not interval-certified invertibility proofs.

For every tested on-site/multiplier basis perturbation and field source, the pointwise A–B projector derivative is at most 1.14e-15. This supports the claimed absence of first-order Fock bond mixing in this setting, rather than assuming it in the on-site response solve. A block-structure explanation is that the unperturbed bipartite Hamiltonian is off-diagonal in sublattice, while these perturbations are on-site. On a gapped branch, the projector derivative lies in the diagonal sublattice blocks. This observation does not establish uniqueness or stability against arbitrary bond-sector perturbations.

## Independent controls and boundary cases

The unperturbed covariance is reconstructed from the full occupied projector; its largest bond fixed-point discrepancy is 6.67e-16. Thus the Jacobian is evaluated at the intended zero-field fixed point, rather than merely at a nominal seed.

A seeded random on-site/multiplier direction is also checked by directly diagonalizing `H0 +/- epsilon dH`. The step is chosen relative to the minimum unperturbed spectral gap and perturbation norm. Halving it twice reduces the derivative discrepancy by approximately four at each step. Final relative projector-derivative errors range from 3.00e-9 to 6.23e-9. These checks exercise the Fréchet implementation separately from the analytical response comparator.

`dirac_mesh_probe.py` then calls the candidate's existing nonlinear finite-difference diagnostic on meshes 3, 6 and 9. Each call rejects the h=0.002 row as unconverged. No susceptibility from those failed rows is reported or used as confirming evidence. The analytic-Jacobian probe deliberately avoids zero modes and therefore cannot clear this separate domain. The existing note already acknowledges difficulty on Dirac-point meshes; this pass adds explicit unresolved small-mesh controls, not a new claim that the continuum constants are wrong.

Recommendation: preserve the successful full-Jacobian comparison, and state the nonzero finite-mesh spectral-gap assumption when invoking this derivative argument. If exact-Dirac meshes are included in a finite-mesh validation claim, specify a controlled zero-mode/field-limit prescription and provide converged evidence; a returned algebraic mesh constant alone does not supply that check. Do not change convergence tolerances to turn rejected rows into successful evidence.

## Warrant, reproduction and ownership

`linear_response_probe.py` and `linear_response_evidence.json` preserve the full on-site experiment, singular values, response tensors and finite-difference controls. `dirac_mesh_probe.py` and `dirac_mesh_evidence.json` separately preserve the rejected boundary cases. Runs used uv Python 3.12, NumPy 2.5.5 and the repository's Bloch builder, with one BLAS thread in the namespace sandbox. The Dirac diagnostic was wrapped in agent-silent `proj-run`.

Warrant: `numeric_oracle` for the stated finite meshes and coupling magnitudes. No formal all-mesh theorem, complete bond-sector stability analysis, independently derived spin-to-parton Hamiltonian map, physical bulk cubic mass or thermodynamic susceptibility approximation error is certified. The prior quadrature audit and its finite-volume-versus-continuum interpretation recommendation remain in force. No production source, owner worktree, hypothesis threshold or ledger was changed.

Record the positive scoped result and zero-mode boundary on existing issue #30. No duplicate issue is needed for the passing finite-mesh implementation. Agent owns evidence and later independent replay; constructive owner owns any exposition or source/test changes. PI action: none.
