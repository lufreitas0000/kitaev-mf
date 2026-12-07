# Independent full-response / RPA audit — 2 December 2026

The momentum-space RPA response agrees with a separately constructed full fixed-point Jacobian in the tested uniform and folded finite-momentum cases. The finite-field case exercises nonzero bond feedback, so its agreement goes beyond the earlier on-site-only check. A minor cell-size reporting mismatch remains in the K-point recommendation.

## Candidate and independent reference

Candidate `3439378d4738b66efa8f0056cd83353951ccb31b`, audited on `audit/exact-pt-20261202`. The relevant `phase_stability.py` source is unchanged from PR #40 head `59f36f94328f100bf3e7ee52ab2dab5530091a39`, so these results apply to that implementation too. No production source, active owner worktree, threshold or ledger is changed.

`full_response_reference.py` linearizes every real directed-bond covariance entry U, every independent skew on-site covariance entry V and every multiplier. It uses the production Bloch builder as a declared dependency, but constructs occupied-projector Fréchet derivatives and Fourier-integrated correlators independently with NumPy. It does not use the RPA vertices, Lindhard weights, interaction matrix, gauge Schur complement, whitening or inverse-response implementation.

The reference residual consists of all U/V fixed-point equations plus the on-site gauge constraints. A least-squares solve records rank, singular values and residuals; both tested cell sizes have full numerical rank. The RPA result is compared only after solving the full reference. Its six-channel uniform response is summed over both sublattices and divided by two to obtain the per-site normalization used here.

## Uniform zero-field response

The pure K=-1 flux-free background is reconstructed for each non-Dirac mesh. There are 48 bond entries, 12 skew on-site entries and six multipliers, giving a 66-variable reference.

| Mesh | Independent uniform [111] response per site | Full RPA discrepancy | Spin-only RPA discrepancy |
| --- | --- | --- | --- |
| 10x10 | 0.751562592816285 | 1.56e-15 | 2.11e-15 |
| 17x17 | 0.753366082746945 | 1.00e-15 | 2.11e-15 |

Background residuals are below 4.45e-16, linear-system residuals below 4.45e-15 and the reference Jacobians have rank 66. Bond response norms are below 6.46e-15, consistent with the previously tested zero-field first-order bond cancellation. Both RPA variants therefore agree in this limit; that agreement alone would not exercise coupled Fock feedback.

## Folded finite-field M-point response

The second comparison uses K=-1, J=0.05, Gamma=0.1 and field (0.06,0.04,0.05). A four-site rectangular cell is converged on an 8x8 mesh. Its source is a z field with signs (+,+,-,-), corresponding to primitive momentum q=(1/2,1/2). The reference has 96 bond entries, 24 on-site entries and twelve multipliers: 132 variables.

The corresponding two-site RPA uses exactly the folded primitive quadrature, not a separately chosen mesh. The four-site and combined primitive Bloch spectra agree within 1.78e-15, checking the folding and background correspondence before comparing responses.

- Independent full fixed-point response per site: **0.8738118422519714**.
- Full RPA response: **0.8738118422519745**, discrepancy **3.11e-15**.
- RPA with Fock channels intentionally disabled: **0.8722297043731284**, difference **0.001582137878843** from the full reference.
- Reference bond-response norm: **0.098910081060837**.

The nonzero bond response and spin-only difference make this a control that genuinely exercises the full Fock feedback. The disabled-channel result is an intended approximation, not a newly reported implementation defect.

The full reference has rank 132, background residual 7.45e-13, linear-system residual 4.47e-15 and gauge-response residual 1.35e-15. The candidate reports a positive fluctuation-Hessian minimum in this example. Agreement of the response does not independently establish every fluctuation eigenvalue or a physical-spin phase boundary.

## Cell-size reporting recommendation

At q=(1/3,2/3), `classify_instability_wavevector` returns class `6site_K_120deg` and recommends the string `make_honeycomb_supercell(3, 3) (6-site / 120-deg order)`. Executing that factory gives **18** sublattices/sites, not six.

The 3x3 cell is commensurate with K, so this is not a claim that the proposed geometry is invalid. Its size should be labeled accurately. If a minimal six-site cell is intended, it needs a suitable index-three Bravais supercell; for example integer translations (1,1) and (-1,2) both give unit K phase and have determinant three, hence three primitive cells and six physical sites. The existing axis-aligned 3x3 factory instead has index nine and eighteen sites.

Recommend either reporting the actual 18-site geometry or providing a distinct six-site construction and verifying commensurability. A momentum-class label alone also does not prove a particular 120-degree spin texture; keep the inferred period separate from the actual mode content. No production geometry implementation is proposed by this audit.

## Verification, limits and handoff

`rpa_probe.py` and `rpa_evidence.json` preserve the comparisons, including the deliberate Fock-disabled control and factory-size witness. `full_response_reference.py` preserves the independent Jacobian construction. The existing focused RPA symmetry/uniform/folded-oracle regression is recorded in `rpa_targeted_pytest.txt`.

The reference Jacobians are additionally checked in a seeded random direction containing bond, on-site and multiplier components, by direct diagonalizations of H0 +/- epsilon dH and finite differences of the complete residual map. Halving the step twice reduces the discrepancy by approximately four at each step; final relative derivative errors are 4.02e-10 (10x10 Gamma), 1.15e-10 (17x17 Gamma) and 2.53e-10 (folded finite-field M). The existing focused regression passed unchanged: one passed, four deselected in 2.43 seconds.

Runs used the uv Python 3.12 environment with one BLAS thread inside the workspace namespace sandbox; numerical probes used agent-silent `proj-run`. Warrant: `numeric_oracle` conditional on the existing Bloch representation, converged backgrounds, gapped finite quadratures and the stated response channels. No all-q theorem, continuum limit, unstable-mode classification, physical projection equivalence or complete variational stability proof is certified. No broad test suite or CI pass is claimed.

Record the supported response cross-check and cell-size clarification on existing translational-validation issue #29, linked to PR #40. No duplicate issue is needed for the passing RPA response. Agent owns evidence and later independent replay; constructive owner owns any source/test or exposition changes. PI action: none.
