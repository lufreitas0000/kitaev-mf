# Independent exact-perturbation contract audit — 2 December 2026

The compressed Feshbach implementation survives the bounded independent matrix checks performed here. A separate provenance defect exists in the new susceptibility-anchor loader: it accepts modified table values while attaching the canonical export hash, and silently substitutes packaged anchors for an explicitly requested missing file. These behaviors undermine the evidence trail of the new error-budget builder.

## Scope and isolation

- Candidate: `3439378d4738b66efa8f0056cd83353951ccb31b`, including exact-PT contract commit `a110ce6` and auxiliary-gap/error-budget commit `3439378`.
- Owner branch inspected: `feat/f4-issue12-exact-pt-and-issue30-bz-integral`.
- Independent worktree/branch: `.worktrees/audit-exact-pt-20261202`, `audit/exact-pt-20261202`.
- The audit modifies only this dated evidence directory. Production source, owner worktrees, ledgers and immutable criteria remain unchanged.
- Warrant: executed software counterexample and finite-dimensional numerical identities, not release acceptance or proof of the entire perturbation program. The parity theorem, exhaustive sector classification and claimed continuum auxiliary-gap derivation are outside this bounded pass.

## Supported compressed-resolvent behavior

`contract_probe.py` constructs six deterministic complex Hermitian examples with retained rank 1, 2 or 3 and eliminated rank 4. It checks energies below the eliminated spectrum and energies in a spectral gap. Reference second/third-order operators use a full-space inverse compressed by Q, separately from the candidate's eliminated-block eigendecomposition. Their spectra agree within 3.1e-18 and 5.5e-20, respectively.

The projected block of the inverse of the full perturbed Hamiltonian has the same spectrum as the candidate's inverse `E-F(E)` within 1.8e-15. Shifting H0 and E by seven shifts the exact Feshbach eigenvalues by seven within 3.6e-15. The below-spectrum/in-gap flags are correct in all cases. These tests support the fixed-label compressed construction and energy-shift covariance in the tested finite examples; they are not a universal resolvent-domain proof.

An exact three-state control also clarifies wording in `t14` section 4: H0=diag(0,0,2), P=diag(1,1,0), and V coupling only the first retained state to Q with amplitude 1/5 gives H2=diag(-1/50,0). Thus nonzero QVP implies a nonzero negative-semidefinite second-order operator below Q, but does not imply negative definiteness on all of Ran(P). The code returns the correct spectrum [-0.02,0]. Prefer that precise statement in exposition.

The existing focused W001-FND-02/03/05 regression is preserved in `targeted_pytest.txt`. No production correction was made by the audit.

That regression passed unchanged: one passed, six deselected in 1.23 seconds. A useful mental image for the rank-two control is a retained state with no virtual coupling: the coupled state shifts downward, while the uncoupled state remains a zero direction of H2. Nonzero coupling somewhere does not move every retained state.

## Provenance counterexample

`load_kitaev_numerics_chi_anchors(path)` parses supplied table rows, then constructs `ExternalSusceptibilityAnchor` objects whose `source_sha256` field defaults to the hardcoded canonical digest. It does not compute the supplied file's digest or verify its metadata. `build_issue30_error_budget(chi_dat_path=path)` consumes those rows without an integrity check.

The probe reads the actual producer table, verifies that its digest matches the canonical constant, and changes only N=8 chi_iso_111 in a disposable copy:

| Quantity | Canonical input | Modified temporary input |
| --- | --- | --- |
| N=8 chi_iso_111 | 2.154700538379 | 4.309401076758 |
| Actual file SHA-256 prefix | ddfa082714e5 | 1d32bcd25e5c |
| Loader's reported source SHA-256 prefix | ddfa082714e5 | ddfa082714e5 |
| Budget ED/MF uniform-response ratio | 2.859132775453 | 5.718265550906 |

The full hashes, modified row and resulting budget are in `contract_evidence.json`. No source export or real consumer table is modified. The inconsistent spin-half companion value is also accepted; this demonstrates that the loader does not enforce those semantic invariants either. The central defect is false byte attribution, not the mere existence of an API supporting custom data.

When passed an explicit nonexistent path, the loader returns the same packaged anchors as the canonical table. This prevents callers from distinguishing a successful requested-file load from a missing-input fallback. Omitting the path intentionally may reasonably choose a packaged snapshot; that should be a separate, recorded source mode.

## Recommended correction and acceptance

For file-based input, require the requested file to exist, compute its actual digest, and validate it against the explicitly selected pinned export or a declared metadata policy. Carry the actual source identity into the comparison output. Reject mismatch when the caller requests a pinned reference; do not stamp arbitrary custom data with the canonical hash. Keep intentional packaged-snapshot mode available when no file is requested, with its origin stated explicitly.

Add mutation controls that change a coefficient, remove the requested input or provide incompatible metadata, and verify the intended rejection or explicit custom-source handling. Preserve the positive canonical-input case and the current numerical anchors. A correction receipt should include its exact commit, tests and evidence for independent replay.

Route the reproducible provenance defect as a focused issue related to existing #30. Record the supported Feshbach checks and semidefinite wording on existing #12. The original generic ingestion preflight at consumer `59f36f9` remains historical evidence; the new loader and error-budget builder first appear in the newer candidate inspected here.

## Reproduction and limits

Run `contract_probe.py` with the canonical producer `.dat` path as its argument. It uses temporary files for all mutations and prints JSON. The preserved output was produced in the namespace sandbox using the branch's uv Python 3.12 environment, NumPy 2.5.5 and SciPy 1.18.1, with one BLAS thread. Imported production modules also require the repository's Torch dependency, installed from the shared uv cache.

No matched finite-torus mean-field calculation, continuum extrapolation, physical cubic mass coefficient, full parity audit or citation verification of the new auxiliary elliptic derivation is implied. Those scientific claims still need their own evidence. The constant canonical susceptibility values themselves remain independently supported by the earlier numerics audit.

The read-only repository compression snapshot records 82 production Python files, 22,125 lines, 140,052 surface tokens and clone redundancy 0.360583. It flags the existing 940-line `services/real_space.py`; that file is unchanged by the two feature commits under review. This is passive structural evidence, not a new scientific finding or a request to refactor an active owner's code. No full literature/vault or release-lineage clearance is claimed by this bounded contract audit.

Agent owns evidence, GitHub recommendations and subsequent independent replay. Constructive owner owns corrections. PI action: none for this bounded recommendation.

## Published handoff

The candidate is now published as PR #41 at the same reviewed commit. The provenance recommendation is [issue #42](https://github.com/lufreitas0000/kitaev-mf/issues/42); the scoped positive Feshbach receipt and semidefinite wording recommendation are [recorded on issue #12](https://github.com/lufreitas0000/kitaev-mf/issues/12#issuecomment-7353063625). Both were read back from GitHub. Evidence commit: `ccf79a1`.
