# Independent foundations audit — 2026-12-02

Three exact counterexamples require corrections to the current Majorana mean-field theory notes. They concern representation content, the distinction between a global corner embedding and local operator lifts, and the topology of reducible odd-dimensional representations. These findings do not establish an error in a computed phase diagram.

Those are the first-pass findings. The continued verification below adds a finite-torus spectral counterexample and a full-Wick counterexample to the proposed cubic saddle. This remains an ongoing advisory audit, not a complete certification of QSL foundations.

## Scope and authority

The owner explicitly authorized a separate temporary branch and publication of recommendations as GitHub issues in this conversation. This advisory audit does not claim an automated district turn, unpause a ledger, grant release acceptance, or change production science. The initial district dry-run declined a claim because the mean-field district is paused at its milestone checkpoint. The subsequent owner instruction authorizes this separate process.

Reviewed candidate: `32e555e8a4723a0dbc1386fc16316a1ce1a4117f`, on `doc/majorana-scmft-theory-notes`. Audit branch: `audit/independent-foundations-20261202`, in its own worktree. Source: `doc/notes/majorana_scmft_theory/majorana_scmft_theory.tex`. Attribution: OpenAI Codex, independent conversation and independently written oracle; no cross-vendor certification or second-reviewer approval claimed. The source's complete development lineage has not been independently established.

## Findings and recommendations

### R1 — Replace the multiplet-existence criterion

The theorem at source line 1227 states that a spin S occurs iff Jmax >= S and Jmax-S is a nonnegative integer. Both directions fail. On the real spin-3 vector module in seven dimensions, the spinor weights are the eight half-sums of signs times (1,2,3), yielding V3 + V0. Spins 1 and 2 satisfy the proposed criterion but are absent. Conversely, the quaternionic spin-3/2 module in eight real dimensions gives V2 + 2 V(3/2) + 3 V0, so spin 3/2 occurs despite Jmax-S=1/2. The note itself lists both decompositions at line 1238.

Keep the additive highest-spin formula; replace the occurrence claim by character multiplicities m(S)=a(S)-a(S+1), where a(m) is the Cartan weight multiplicity. Add exact tests for both counterexamples, the trivial representation, and the two spin-1/2 families. Warrant: exact character enumeration plus the standard SU(2) character subtraction argument; no general formal proof checked.

### R2 — Distinguish global corner embedding from the local spin-supported lift

The definition pi+(X)=iota X iota† at Eq. `canonical-embedding` implies pi+(I)=PG and pi+(S_i^a)=L_i^a product_(k != i) P_(+,k). It does not imply the displayed equality pi+(S_i^a)=L_i^a on the full enlarged lattice space. On three sites, take H=S_1^z S_2^z tensor I_3. The local lift L_1^z L_2^z has rank 16, while the corner embedding L_1^z L_2^z P_(+,3) has rank 8. On the Gaussian product state |up,up,0>, their expectations are 1/4 and 0. Their physical restrictions agree.

Retain the valid compression homomorphism and quotient statements, but explicitly name H_loc,0=H(L) separately from pi+(H)=PG H_loc,0 PG. Audit the vacancy and 25%-bond-weight interpretation at line 1386: that argument concerns a local lift; the canonical corner vanishes on every parity block except the all-physical block. Recheck the interpretation of eta=0 energies without changing any existing data. Warrant: exact finite operator counterexample and tensor-product identity; no solver rerun.

### R3 — State group descent using the actual central action

At line 1339, odd M is asserted to force integer-spin Majorana vector modules. A quaternionic spin-1/2 real module R4 plus a trivial real line gives a valid su(2) -> so(5) homomorphism. Three explicit rational skew generators satisfy the su(2) brackets exactly. The nontrivial central element of SU(2) maps to diag(-I4,+1), not I5. Thus the map exists from SU(2) but does not descend to SO(3); odd dimension itself does not forbid the representation.

Separate existence of an orthogonal SU(2) representation from descent to SO(3) and PSO(M). Express descent by the image of -I2, including reducible mixtures of real and quaternionic blocks. Recheck the neighboring statement about the center of PSO(2n): quotienting by the center of SO(2n) does not give that quotient a new nontrivial center in general (PSO(4) is already displayed as SO(3) x SO(3)). Warrant: exact rational Lie-algebra matrices and analytic exponentiation from Q_z^2=-I4/4. The broader projective-group discussion has not received a full audit.

## Reproduction and evidence

`oracle.py` uses only the Python standard library, rational arithmetic, and integer multiplicities. It imports no production modules and uses no random seed or floating-point tolerance. Run from the repository root:

```sh
python3 -B doc/audits/independent-foundations-20261202/oracle.py
```

The recorded run used the workspace namespace sandbox (`llm.runtime.sandbox.wrap` and its scrubbed environment): all assertions passed, exit status 0. `evidence.json` records the exact output. The script is audit evidence, not a replacement production test suite. No numerical solver suite, PDF render, or release gate was run because no production code or manuscript source was edited.

## Four audit lenses and limits

- Literature: checked Schaden and Reuther, *Bilinear Majorana representations for spin operators with spin magnitudes S > 1/2*, arXiv:2212.07837v2, especially sections IV.1–IV.3 and Table 1. The published article is Physical Review Research 5, 023067 (2023), DOI 10.1103/PhysRevResearch.5.023067. Its spin-3 content independently agrees with R1; its local Abrikosov operators support the distinction in R2. Also consulted the local Fu–Knolle–Perkins source card, explicitly marked scientifically unreviewed. NotebookLM was unavailable in the tool inventory: `nlm_queried: false`. No Lean or Mathlib certification was attempted.
- Counterexamples: three finite, exact, independently written oracles above. They falsify the stated universal claims in the pinned document; they do not quantify errors in physical observables.
- Compression: the existing compression audit on the candidate's unchanged `src/` reports 41,321 Python tokens and 29.8% clone redundancy. This is informational, not a correctness finding or an optimization target. KEEP the compression/quotient result and highest-spin formula; GENERALIZE the multiplet and central-action criteria; distinguish the two operator constructions rather than adding ad hoc exceptions.
- Communication: the room-and-projection mental image is useful, but the note switches between removing every unphysical global sector and locally turning an unphysical site into a vacancy. R2 makes the difference falsifiable with one spectator. The classification language must also distinguish a maximum allowed spin from the actual multiplet spectrum.

Existing issues #27 and #6 were read. No existing issue matching the three specific findings was found among all 12 issue records or targeted searches for highest, embedding, and quaternionic. Publish these as bounded child recommendations linked to #27; they do not replace that issue's broader projection program.

## Correction acceptance and ownership

The owning theory/development team should return a correction receipt with a pinned commit, changed claims, relevant algebraic tests, and downstream interpretation review. Independent re-audit of that corrected revision is required before these findings are called resolved. PI action: none for these bounded recommendations. Scientific choices about approximation families and release integration remain owner-controlled.

Primary source: https://arxiv.org/html/2212.07837v2

## Published recommendations

- R1: [Replace the false spin-multiplet existence criterion — issue #34](https://github.com/lufreitas0000/kitaev-mf/issues/34).
- R2: [Distinguish global physical embedding from local spin lifts — issue #35](https://github.com/lufreitas0000/kitaev-mf/issues/35).
- R3: [Correct odd-dimensional group descent and central-action claims — issue #36](https://github.com/lufreitas0000/kitaev-mf/issues/36).

All three were published on 2026-12-02 after deduplication and link to the pinned evidence commit `007a61856a4ad716467654a33ec19363eb067d89`. The audit branch is retained pending developer responses and independent correction review; no merge is requested by this report. The exact oracle was replayed under the namespace sandbox using the worktree's `uv` Python 3.12 environment, and its output matched the committed evidence byte for byte. The branch push passed the existing workspace pre-push guard and QSL fiscalization hook after creating that environment.

## Continued verification: physical exact limit and cubic interactions

The previous work completed evidence and published issues, so the preceding turn constituted progress. On continuation, the primary theory branch remained at the same reviewed candidate, and issues #34–36 were open with no responses. The owner requested continued independent work. The audit remains separate from the paused automated districts.

### R4 — Finite parity sectors are not universally spectral twins

Source lines 1087 and 1388 assert spectral twins across all local-parity sectors at the pure-Kitaev point. Under the site's plus/minus chiral-doublet identification, a sector with local parities d_i has the spin block H_d = sum_(ij,a) K_a d_i d_j S_i^a S_j^a. One minus parity flips the three incident bond coefficients. This does not imply equality of physical spin-block spectra, even if the corresponding unprojected matter hopping matrices are gauge equivalent.

A concrete eight-site periodic honeycomb has A(x,y)=2(x+2y), B(x,y)=A(x,y)+1, x,y modulo 2, with z edges A(x,y)-B(x,y), x edges A(x,y)-B(x+1,y), and y edges A(x,y)-B(x,y+1). This is a simple connected trivalent graph with one bond of each color per site. Use ferromagnetic K=-4 in spin units, equivalently H=-sum_b sigma_i^a sigma_j^a in Pauli units. For H and the block with one parity at vertex 0 reversed:

| Quantity | All-plus parity block | One-minus parity block |
| --- | ---: | ---: |
| Tr(H^12)/256, exact | 452493312 | 449857536 |
| Lowest energy, numerical | -6.928203230275496 | -6.292528739883954 |

The normalized trace moments agree at every order from zero through eleven, but differ at order twelve. Thus low-order moment checks would miss the counterexample. A second construction of the 256-dimensional computational-basis matrices confirms moments 2, 4 and 12 exactly with bounded int64 arithmetic; 256*12^12 < 2^63 guarantees no overflow. A physical pi rotation about z at vertex 0 flips only the x and y incident bonds and preserves the twelfth moment, providing a distinct sign-change control. Numerical eigenvalues are supplementary; the exact trace inequality already rules out isospectrality.

Recommendation: retain the conditional projection theorem (an exact extended eigenstate with nonzero physical projection projects to the same energy), but replace the universal spectral-twin argument with explicit physical matter-parity and boundary-sector conditions. Separate the thermodynamic bulk energy density from finite-torus physical energies; no thermodynamic conclusion follows from this eight-site counterexample. Cross-links: existing #12 owns finite-volume parity specifications, and #27 owns projection methodology. This finding targets a specific new assertion and should be a bounded child correction rather than a replacement work program.

Reproduction: `finite_torus_probe.py`, with Python 3.12 and NumPy 2.5.5 installed through uv. `finite_torus_evidence.json` records the sandboxed output. Exact Pauli-polynomial arithmetic and exact matrix trace arithmetic are separate constructions; both share the explicitly specified graph. No production implementation is imported. Literature: Pedrocchi, Chesi and Loss, *Physical solutions of the Kitaev honeycomb model*, arXiv:1105.4573v2 / Physical Review B 84, 165414 (2011), explicitly establishes dependence of physical fermion parity on flux and boundary conditions. The present trace comparison is an independent finite calculation, not a result attributed to that paper.

### R5 — The displayed cubic saddle omits Gaussian cross contractions

Source lines 602–618 give a three-bilinear saddle with phi_r=<O_r>, mu_1=kappa phi_2 phi_3 cyclically. Its energy is kappa times the product of the three selected bilinear means. That is a restricted factorization, not general Gaussian Wick contraction for six Majoranas.

Take three sites with Majorana indices 0–3, 4–7, 8–11. Set the pure covariance to six disjoint positive pairings (0,4), (1,8), (5,9), (2,6), (3,10), (7,11), with reverse entries negative. Every onsite block is zero, so all local gauge first moments vanish. Let O1=i gamma0 gamma1, O2=i gamma4 gamma5, O3=i gamma8 gamma9. All three means vanish, but <O1 O2 O3>=Pf(Omega restricted to [0,1,4,5,8,9])=1. The displayed saddle gives mu_r=0 and energy zero for this parent; the exact Gaussian expectation of kappa O1 O2 O3 is kappa. This compares functionals on the same parent; it does not claim that this parent is the ground state of a physical chiral spin model or a self-consistent solution of the restricted saddle.

An independent 64-dimensional Jordan–Wigner Fock construction verifies a rank-one projector, zero means, unit triple-product expectation, and joint physical projection weight 1/4. All Fock checks use exact equality on exactly representable dyadic matrix entries; the Pfaffian calculation uses rational arithmetic. The selected parent therefore is neither a mixed-state artifact nor a zero-physical-projection example.

Recommendation: label the three-bilinear saddle as a restricted channel approximation, or derive the full six-Majorana Wick functional and its gradient before extending the quartic equivalence theorem to H3. For E=E1+E2+E3, homogeneous in covariance of degrees one, two and three respectively, Euler counting requires the scalar tangent counterterm -E2-2E3. The theorem at lines 714–727 explicitly derives the quadratic-interaction case; it should remain scoped to that case unless generalized. Also specify the multiplier contours and normalization in the purported exact delta identity: an integral over real mu of exp[-Delta_tau mu(O-phi)] diverges; a Fourier contour and its time-step factors must be supplied before the representation is called exact.

Reproduction: `cubic_wick_probe.py`, and `cubic_wick_evidence.json`, sandboxed Python 3.12 with NumPy 2.5.5. The full-Wick requirement agrees with Hackl and Bianchi, *Bosonic and Fermionic Gaussian States from Kähler Structures*, arXiv:2010.15518v4, Proposition 8: all pairings contribute. No production chiral service or numerical phase diagram was audited in this pass.

### Continuation limits and next verification

The broad projection and stationarity concerns already appear in #27 and #29, so they should not be republished merely as new questions. The two findings above add concrete evidence against distinct assertions in the current notes. The main quartic multi-channel HS equivalence remains not independently established: an explicit channel-resolved action and normalization are still needed to compare its saddle against the full Wick functional. Pair-occupation sign and pure-state-manifold notation were also noticed but have not been promoted to separate issues in this pass.

The next bounded scientific check should verify the derivation repository's ring-exchange operator against the physical plaquette axes and downstream data consumption, consulting the current owner response before duplicating the existing issue. All corrections to this report's findings still require pinned correction receipts and independent re-audit. PI action: none at this stage.

Continued-pass recommendations published on 2026-12-02:

- R4: [Physical finite-torus parity blocks are not universal spectral twins — issue #37](https://github.com/lufreitas0000/kitaev-mf/issues/37).
- R5: [Cubic auxiliary-field saddle omits Gaussian cross contractions — issue #38](https://github.com/lufreitas0000/kitaev-mf/issues/38).

Both issues link the exact source revision and evidence commit `60dc07a81c5281c60a956ea03590464cc88637eb`. The next repository's existing ring-exchange issue (`kitaev-derivation#8`) was checked: open, with no comments at this checkpoint. Its working tree has an existing untracked `.worktrees/` directory, which must be preserved. The active advisory goal remains ongoing.

## Producer correction follow-through: ring exchange

The continued audit independently reproduced the ring-exchange correction on `kitaev-derivation` candidate `1db307092d45232a9af513d74aa453049e0ce841` using a separately constructed 924-state occupation-bit Fock calculation and 4096-string Pauli decomposition. Both mixed-hopping cases agree with the candidate winding matrices to maximum entry differences below `9e-19`; 12 targeted ring/export tests passed in the sandbox. This verifies the bounded correction at that revision, not the complete PR or a microscopic material derivation.

The [producer report and reproducible oracle](https://github.com/lufreitas0000/kitaev-derivation/tree/audit/independent-foundations-20261202/doc/audits/independent-foundations-20261202) and [scoped issue receipt](https://github.com/lufreitas0000/kitaev-derivation/issues/8#issuecomment-7351538505) document the evidence. The active mean-field copy still contains the superseded ring column, so [consumer issue #39](https://github.com/lufreitas0000/kitaev-mf/issues/39) requests a scoped quarantine/schema handoff. A source/script search found no explicit numerical use of that column; no phase-diagram contamination is asserted. The next bounded verification concerns physical-hopping truncation accuracy under the producer's existing issue #7. The advisory goal remains active.
