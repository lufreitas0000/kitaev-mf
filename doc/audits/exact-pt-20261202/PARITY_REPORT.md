# Independent physical-parity and flux-spectrum audit — 2 December 2026

The current parity-selected matter construction reproduces the full physical-spin spectra on the eight- and twelve-site tori, including multiplicities. An independent eighteen-site plaquette measurement also supports its zero-flux ground-state assignment. A deliberately altered parity rule exposes a weakness in global-anchor-only checks: it reproduces the eighteen-site ground energy and count while assigning the ground states to incorrect flux sectors.

## Candidate, contract and independence

Candidate: `3439378d4738b66efa8f0056cd83353951ccb31b`, PR #41. Work is isolated on `audit/exact-pt-20261202`; no production source, owner worktree, threshold or ledger is changed.

The Hamiltonian is the periodic, untwisted physical-spin Kitaev model `H=-sum sigma_i^a sigma_j^a`, with two sites per cell, x/y bonds to neighboring cells and z bonds within a cell. `parity_probe.py` constructs it and its six-spin plaquette operators by signed Pauli permutations, independently of the production spin-Hamiltonian and plaquette builders. Every plaquette squares to identity, commutes with H and the product of all plaquettes is identity, checked by exact sparse arithmetic for these Pauli matrices.

For every even flux mask, the probe builds the joint spin projector. Disjoint nonzero projector-column supports provide a normalized sector basis. Explicit checks establish its rank, orthonormality, projector membership and invariance under H before diagonalizing the compressed physical-spin Hamiltonian. Separately, the probe constructs all physical matter-Fock energies selected by the candidate's occupation-parity predicate, aggregating the four gauge-holonomy seam choices. This tests the full spectrum, rather than only a selected low-energy anchor.

## Full spectra and gauge controls

| Torus | Physical dimension | Flux sectors | Dimension per flux sector | Maximum full-spectrum discrepancy |
| --- | --- | --- | --- | --- |
| 2x2, eight spins | 256 | 8 | 32 | 8.89e-15 |
| 2x3, twelve spins | 4096 | 32 | 128 | 5.69e-14 |

Within individual flux sectors the largest discrepancy is 5.87e-14. All state counts and multiplicities agree. The global spin energies, counts and first gaps are:

- Eight sites: E0=-6.928203230275514, one ground state, first gap 0.456067275275933. The ground state has four visons.
- Twelve sites: E0=-9.800282700243104, four ground states, first gap 0.429167259677152. One ground state is flux-free; the other three lie in four-vison sectors.

For zero flux and a representative two-vison mask at each size, both an A-site and a B-site gauge transformation are tested for all four seam choices: 32 transformations in total. Reconstructed physical Fock spectra remain unchanged, with maximum discrepancy 2.67e-15. These controls support gauge invariance for the tested local transformations.

Aggregation over holonomies does not independently identify each matter seam label with a particular spin Wilson-loop eigenvalue. Nor does spectral agreement establish every spatial plaquette-label convention: translations of a complete flux pattern can be isospectral. Those operator-level label bridges remain separate requirements for position-sensitive observables.

## Odd-torus sign falsifier and direct spin resolution

The probe enumerates sector ground energies on 3x3 twice: using the current rule, and omitting its extra odd-cell factor while holding the rest of its convention fixed. Both give E0/18=-0.793972367896066 and total ground count three. Their sector assignments differ:

- Current rule: all three ground states are zero flux, in seam choices (+,-), (-,+), (-,-).
- Sign-flipped control: three six-vison ground sectors, with masks 238, 371 and 413, each in seam choice (+,+).

Thus global ground energy and degeneracy alone do not falsify this sign error. The audit initially expected those quantities to change and stopped at that failed expectation. The final probe records the actual counterexample, and explicitly checks that the wrong-sign control preserves the global anchors while changing the flux attribution. No production tolerance or scientific criterion was loosened.

`n18_flux_probe.py` resolves this ambiguity directly in the physical spin Hilbert space. It independently reconstructs the Hamiltonian and all nine plaquettes, recovers two ground states in even global-Z parity and one in odd parity, and measures each plaquette on their combined three-state subspace. Every W_p acts as +I: the largest norm of `(W_p-I) ground_basis` is 9.89e-14, and the ground-state residual is 4.43e-14. The measured energy per site is -0.7939723678960662. This supports the current zero-flux assignment and rejects the six-vison attribution for this recovered physical ground space.

The prior independent N=18 energy/subspace reference is linked by its actual file hash in `parity_evidence.json`; it comes from the earlier numerics audit at candidate `d967ce2c48172116a98ec17bbdc28703124f5d19`. The new plaquette measurement is a separate run, not an inference from that reference's scalar susceptibility.

## Primary source and communication correction

The inspected primary source is [Pedrocchi, Chesi and Loss, Physical solutions of the Kitaev honeycomb model, arXiv:1105.4573v2 / PRB 84, 165414 (2011)](https://arxiv.org/pdf/1105.4573). Its physical projector is given in Eq. (10), with the geometric exponent depending on the torus and an explicit normal-mode determinant; Appendix B ends with Eq. (B11). The paper stresses dependence on lattice labeling. In its convention the exponent is `L1+L2+M(L1-M)`.

The candidate note's reference to this paper's “Eq. 31” should be corrected. Keep the repository's Clifford/SVD derivation explicit and state the ordering, bond orientation and normal-mode determinant bridge; do not present the repository's differently expressed scalar factor as a verbatim formula from the paper. The finite-spin checks here support the combined implemented convention, rather than replacing that derivation with a copied sign.

The note should also refine the claim that the old sign “fails the N=18 ED anchor”: the direct flux-sector measurement rejects its assignment, while global E0 and g0 alone are insufficient, as the negative control shows. A useful mental image is that the wrong parity filter can place the correct-looking energy at the wrong flux address. A sector observable is needed to tell them apart.

## Verification scope and recommendation

The four selected existing parity/flux/zero-mode/exhaustive-enumeration tests passed unchanged: four passed, three deselected in 1.36 seconds. They are recorded in `parity_targeted_pytest.txt`, separately from the independent full-spectrum and plaquette probes. Runs used uv Python 3.12, NumPy 2.5.5 and SciPy 1.18.1, one BLAS thread, the namespace sandbox and agent-silent `proj-run` wrappers. The earlier compression snapshot remains applicable to unchanged production source.

Warrant: `numeric_oracle` for the finite spectra, counts, selected gauge transformations and measured plaquette actions; primary-source inspection for the citation correction. No formal theorem across sizes, skew tori, mode-frame conventions, thermodynamic limit or bulk perturbative mass is certified. The spectra remain floating-point results even though the underlying Pauli/projector checks use exact binary coefficients.

Recommend preserving the positive scoped receipt on issue #12, adding the wrong-sign/plaquette regression, and correcting the citation and global-anchor wording. No duplicate defect issue is needed for a numerically supported implementation. Issue #42's provenance defect remains separate. Agent owns evidence and later independent replay; constructive owner owns any source/test edits. PI action: none.
