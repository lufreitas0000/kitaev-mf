# Independent foundations audit — first bounded pass, 2026-12-02

Three exact counterexamples require corrections to the current Majorana mean-field theory notes. They concern representation content, the distinction between a global corner embedding and local operator lifts, and the topology of reducible odd-dimensional representations. These findings do not establish an error in a computed phase diagram.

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
