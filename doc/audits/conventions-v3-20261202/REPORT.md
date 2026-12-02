# Independent follow-up on the conventions-v3 document revision

The local reflection and multiplier dictionary survives an independent finite-Fock check. The document revision does not correct the five earlier scientific findings, and its claim that export ports have adopted version 3 exceeds the actual runtime interface. The global-versus-local embedding error also appears in the newly expanded conventions page.

## Candidate and scope

This advisory audit pins PR #44 to `b029f497a381bc93c42ab02685038e45e4b88da0`, based on `0b9c38c781f5a97cb3b1486355008d2a8de46940`. It uses the independent temporary branch `audit/conventions-v3-followup-20261202`. Only this dated audit directory is changed. The owner document worktree was clean at the pinned revision before this pass.

The reference to the shared version-3 contract resolves in the separate hub worktree `feat/qsl-conventions-v3`, pinned to `20861b4a96a8bb96ab74b33603d117bb84e7a610`; the ordinary hub main checkout still carries the older contract. This is a rollout dependency, not evidence that the new contract is missing altogether. This pass does not approve that separate contract, its release lineage, or all its numerical claims.

## Supported local identities

`bridge_probe.py` constructs two complex fermions as four Jordan–Wigner Majoranas, and independently constructs the three left and right real skew generator matrices from cyclic Cartesian entries. The production module is imported from this candidate's `src`, and used only as the comparison target and actual port implementation.

All 24 matrix comparisons have exactly zero residual in the executed NumPy calculation: generator dictionaries, reflection, legacy M/G/N matrices, spin operators and multiplier operators for x, y and z. In particular, conjugation by P0 exchanges left and right, and `lambda_v3 = -2 lambda_kmf` preserves the local Fock operator. A pure two-mode Gaussian example gives physical parity +1, canonical covariance Pfaffian +1 and legacy covariance Pfaffian -1. These are finite numerical oracle checks on exactly representable entries, not formal proofs or certification of every lattice adapter.

## Export-interface mismatch: existing issue #25

`CONVENTIONS.md` lines 6 and 27, `KNOWLEDGE_MAP.md` line 7 and the new appendix say that cross-repository export ports standardize on `conventions-v3.0` behind `qsl_bridge.py`. However, the unchanged module declares `CONVENTIONS_VERSION = 'conventions-v2.0'` at line 43. Both `QSLMeanFieldPortState` and `QSLInhomogeneousPortState` default to that tag and reject an explicitly supplied `conventions-v3.0` tag. The probe reproduces both behaviors with correctly shaped finite zero covariances.

The v2 rejection is existing intentional version validation, not an algebra defect or evidence of corrupted arrays. The mismatch is between new adoption wording and the current executable port. The bounded correction is to distinguish canonical v3 mathematical notation from the retained v2 runtime schema, and state the adapter/compatibility policy. If a v3 runtime port is intended, its implementation and acceptance tests need a separate scoped correction receipt. Do not silently relabel existing artifacts or alter solver kernels to satisfy prose.

## Earlier scientific findings remain present

Comparing the complete theory TeX source against the previously audited `32e555e8a4723a0dbc1386fc16316a1ce1a4117f` gives changes only at old lines 18, 145 and 1603, plus the new appendix inserted after line 1655. Thus all five challenged passages below are byte-identical to the earlier source at the same line positions. This is a source-survival check; the earlier counterexample artifacts are linked in the existing issues and were not rerun here.

| Existing issue | Passage still present in this candidate | Required correction scope |
|---|---|---|
| [#34](https://github.com/lufreitas0000/kitaev-mf/issues/34) | Lines 1216–1238: multiplet-existence criterion | Replace the false necessary-and-sufficient condition; preserve the separately scoped maximum-spin formula. |
| [#35](https://github.com/lufreitas0000/kitaev-mf/issues/35) | Lines 377–407 and 1356–1388: corner embedding identified with local lift | Include spectator physical projectors in the global corner embedding; distinguish local supported lifts and their Gaussian energies. |
| [#36](https://github.com/lufreitas0000/kitaev-mf/issues/36) | Lines 1337–1340: odd-dimensional descent and central-action claims | State descent hypotheses and analyze the actual image of the source central element. |
| [#37](https://github.com/lufreitas0000/kitaev-mf/issues/37) | Lines 1087 and 1388: universal finite-torus spectral twins | Qualify finite-volume parity/holonomy selection and preserve conditional projection statements. |
| [#38](https://github.com/lufreitas0000/kitaev-mf/issues/38) | Lines 600–618: cubic three-bilinear saddle | Distinguish restricted channel factorization from the full six-Majorana Gaussian Wick functional. |

The #35 identification is additionally repeated in new `CONVENTIONS.md` lines 38 and 45, where the local L operator is equated to the globally defined pi-plus image. A one-site Fock test cannot see a missing spectator-site projector. A faithful mental image is a physical spin acting at one site versus an operator that also checks every spectator is physical; they act equally inside the physical sector but differ outside it. A spectator in an unphysical state must distinguish them.

All five issues were open with no correction receipt when inspected. The revised appendix supplies no changed proof, counterexample response or tests for those passages. Therefore this pass does not mark any of them verified or resolved. A clean TeX build and a governance gate cannot settle these mathematical objections.

## Structure, reproduction and limits

The candidate changes documentation only relative to its feature base; no production Python changes are present. The passive `compression.json` snapshot audits its `src` tree. This pass requests no compression refactor or scientific-threshold change. NotebookLM and a new literature/vault search were not performed; no full four-pillar release clearance is claimed.

The probe ran in the namespace sandbox using the existing uv-managed Python 3.12 environment from the independent exact-PT worktree, NumPy 2.5.5, and one BLAS thread. It prepends this candidate's `src` path explicitly and records the imported module. The first probe attempt supplied translational shapes to the inhomogeneous constructor and failed that shape guard; the corrected attempt uses each constructor's declared shapes and passed. `bridge_evidence.json` is written atomically only after all comparisons and version checks succeed.

To reproduce, execute `doc/audits/conventions-v3-20261202/bridge_probe.py` from the candidate repository with NumPy and the repository dependencies available, through `llm.runtime.sandbox.wrap` and `env`. Source-survival inspection uses `git diff --unified=0 32e555e8 b029f497 -- doc/notes/majorana_scmft_theory/majorana_scmft_theory.tex`.

No PDF build or visual inspection was independently repeated, no chiral-gap derivation or six-repository port suite was certified, and no merge/release acceptance is implied. The constructive document/port owners return corrections pinned to a commit, tests and evidence. Agent owns independent replay and GitHub recommendations. PI action: none for this bounded follow-up.
