# Independent physical-spin Klein-duality audit — 2 December 2026

The Klein transformation is supported by exact physical-spin operator identities on the compatible eight-site torus. A separate domain defect remains in the four-site rectangular helpers: they accept spin axes outside their compact periodic representation and can construct the wrong magnetic order or return a transformed state with a different energy functional.

## Candidate and exact finite-spin reference

Candidate `3439378d4738b66efa8f0056cd83353951ccb31b`, containing the unchanged PR #40 Klein implementation at `59f36f94328f100bf3e7ee52ab2dab5530091a39`. The audit is isolated on `audit/exact-pt-20261202`; production source, owner worktrees, thresholds and ledgers are unchanged.

`klein_probe.py` independently propagates Klein-group colors on the finite graph using the bond condition `g_i*g_j=gamma_ij`. The resulting eight-site labels agree with the candidate. It constructs a physical-spin unitary as a tensor product of the corresponding local Pauli rotations; irrelevant overall rotation phases cancel in conjugation. The physical 256-dimensional Hamiltonians are built by signed Pauli action using literal couplings, without the production exchange-matrix or Fock-Hamiltonian builders.

On a gamma bond, the relative rotation preserves the gamma component and reverses the other two. Consequently `J sigma_i.sigma_j + K sigma_i^gamma sigma_j^gamma` maps to `-J sigma_i.sigma_j + (K+2J) sigma_i^gamma sigma_j^gamma`. This bond identity supplies the structural argument conditional on consistent graph colors; it does not assume the boundary condition is compatible.

Four dyadic-coupling cases, including a bond-anisotropic case, satisfy `U H(K,J) U^dagger = H(K+2J,-J)` with exactly zero nonzero entries in the sparse difference. All matrix entries in these witnesses use exactly representable binary coefficients. Full 256-level numerical spectra agree within 4.45e-14. At the hidden ferromagnetic-Heisenberg point K=-2, J=1, the recovered ground degeneracy is nine, consistent with the eight-spin ferromagnetic multiplet; no claim of a unique stripy product ground state is made.

Independent graph coloring finds winding conflicts on primitive supercells 2x3, 3x2 and 3x3. The candidate correctly rejects all three through its even-supercell guard. This provides a boundary-condition control alongside the positive operator witnesses.

## Four-site rectangular seed counterexamples

The candidate accepts all three spin axes for `make_magnetic_order_seed`. On the eight-site compatible supercell, all twelve order/axis combinations have the requested bond-sign pattern. On `rectangular_4site`, four combinations do not:

| Axis | Requested order | Actual pattern | Independent normalized bond signs (x,y,z) |
| --- | --- | --- | --- |
| x | stripy | Neel | (-1,-1,-1) |
| x | zigzag | FM | (+1,+1,+1) |
| y | stripy | zigzag | (+1,+1,-1) |
| y | zigzag | stripy | (-1,-1,+1) |

The probe obtains these signs directly from the generated local spin vectors and the bond graph, separately from the production classifier. Local spin magnitudes are one and the on-site covariances square to -I, so these are nonzero saturated witnesses rather than ambiguous low-magnetization states. No self-consistency or ground-state claim is needed to establish the seed-label mismatch.

For example, the accepted x-stripy seed has site signs (+,-,+,-) on (A1,B1,A2,B2). Every bond is antiparallel: it is Neel, not stripy. This is not repaired by relabeling the classifier.

## Rectangular duality domain

The companion note already states that the four-site rectangular transform is exact only in an O_Z-block-diagonal domain on compatible even momentum meshes. The public transformation does not enforce that condition and the seed helper accepts axes that violate it.

At K=-1, J=-1/4, with the accepted FM seed and a 4x4 momentum mesh, the current transformation gives:

| FM spin axis | Original energy/site | Transformed energy/site | Difference | O_Z mixing norm |
| --- | --- | --- | --- | --- |
| x | -0.875 | +0.375 | 1.25 | 2 |
| y | -0.875 | -0.625 | 0.25 | 2 |
| z | -0.875 | -0.875 | 0 | 0 |

The x and y Bloch-spectrum comparison errors are 0.5 and 0.25; z gives zero. The existing verification function exposes these residuals, so they are not silently marked as a successful verification here. The defect is that the public construction accepts the unsupported inputs and produces misleadingly named magnetic seeds or an object described as an exact dual state without an enforced representation boundary.

The restricted rectangular construction does not invalidate physical Klein duality. A larger compatible cell can carry the missing periodic structure, as the eight-site controls demonstrate. The note's qualification should become an explicit API contract.

## Recommendation and acceptance

Specify whether `axis` selects spin polarization, magnetic domain or both. Ensure a requested magnetic order is actually represented on the selected periodic cell. For the current convention, reject unsupported rectangular order/axis combinations or promote them to a compatible cell; do not silently return Neel when stripy is requested.

For rectangular duality, enforce the stated O_Z compatibility conditions or use an explicit representation carrying the required enlarged/twisted periodic data. Preserve the correct z/block-diagonal path and the unrestricted compatible-supercell path. Add x/y rectangular negative controls and independent bond-sign checks, rather than relying only on z-polarized seeds and the classifier's returned name. A correction receipt should identify the exact commit, tests and evidence for independent replay.

## Primary source, verification and limits

The graph-coloring and boundary condition requirement is consistent with [Kimchi and Vishwanath, arXiv:1303.3290v2](https://arxiv.org/pdf/1303.3290), section III: winding loops of a finite periodic graph must satisfy the Klein-group consistency condition as well as local loops. That primary source was inspected live. The source supports the general geometric requirement; the concrete seed and energy counterexamples above come from this audit.

The focused existing Klein regressions are recorded in `klein_targeted_pytest.txt`. The exact operator witnesses, independent graph conflicts, spin patterns and accepted rectangular inputs are recorded in `klein_evidence.json`; `klein_probe.py` is executable and uses the independent Pauli helper from `parity_probe.py` in this directory.

Existing regression result: two passed, three deselected in 5.15 seconds. Their rectangular magnetic-seed checks use the supported z axis, so passing those tests does not cover the x/y counterexamples.

Runs used uv Python 3.12, NumPy 2.5.5 and SciPy 1.18.1, one BLAS thread, the namespace sandbox and agent-silent `proj-run`. Warrant: exact finite-matrix witnesses with binary coefficients, a conditional elementary bond identity, and numerical spectra / accepted-input counterexamples. No formal all-geometry proof, physical phase-diagram validation or release clearance is claimed.

Publish the API-domain counterexample as a focused issue linked to #29 and PR #40, while preserving the positive physical-spin verification. Agent owns evidence and subsequent independent replay; constructive owner owns corrections. PI action: none.
