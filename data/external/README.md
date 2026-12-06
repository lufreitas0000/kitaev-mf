# External Reference Benchmark Data (`data/external/`)

Producer–Consumer boundary contract under `ADR-003` separating independent physical/mathematical oracle software from `kitaev-mf` 4-Majorana Gaussian `scMFT`:

| Subdirectory | Upstream Producer Repository | Exported Reference Data |
| :--- | :--- | :--- |
| `kitaev_numerics/` | [`kitaev-numerics`](https://github.com/lufreitas0000/kitaev-numerics) | Spin-space ED ($N \le 32$), KPM/OFTLM thermodynamics, Clarabel 2-RDM SDP lower bounds, HTE, and iPEPS/VUMPS curves |
| `kitaev_walk_geometry/` | [`kitaev-walk-geometry`](https://github.com/lufreitas0000/kitaev-walk-geometry) | Exact Majorana random-walk moments, Cauchy PV resolvents, and single-defect LDOS tables |
| `kitaev_derivation/` | [`kitaev-derivation`](https://github.com/lufreitas0000/kitaev-derivation) | Idealized Hubbard–Kanamori–SOC 2nd+4th-order BDL couplings (`extended_kitaev_material_couplings.dat`, schema v2) and separate phenomenological 2-mode 924-state Kramers hexagon ring export (`phenomenological_kramers_hexagon_ring_v2.dat`) |
| `historical_unverified/` | Legacy pre-split pilot runs & quarantined v1 exports | Unverified Spin-ED/SDP pilot `.dat` files and superseded `extended_kitaev_material_couplings_v1_superseded_ring.dat` (`SHA-256: 063db9a3...`, `kitaev-derivation#8`) |

## `kitaev-derivation` Schema-v2 Segregation & Consumer Audit (`#39` / `kitaev-derivation#8`)

- **Erratum & v2 Upgrade:** Merged upstream via `kitaev-derivation` `PR #11` (`80909d1`, clean exports from `790e864f`, `ERRATUM_20261202_k_ring_wp_v2.md`). The v1 `extended_kitaev_material_couplings.dat` (`063db9a3ca3b61d4f1a05dcb234cc735b8293d7fba55f6ee4555ac2c6c74e457`) was moved to `historical_unverified/extended_kitaev_material_couplings_v1_superseded_ring.dat` because its `k_ring_wp` column evaluated the anticommuting `XYZXYZ` string instead of the commuting outward-axis string `YZXYZX`.
- **Two Segregated Active Exports:**
  1. `extended_kitaev_material_couplings.dat` (`schema_version: 2`, `SHA-256: 1d0605c9...`): retains strictly the 2nd+4th-order multiorbital `t2g` BDL bond couplings (`J2..Gp_tot` in `spin_12` on the `z`-bond; `Pauli = spin_12 / 4`) with explicit `soc_mode` (`soc_projector_charge_denom` vs. `finite_soc_full66`) and all phenomenological hexagon columns removed.
  2. `phenomenological_kramers_hexagon_ring_v2.dat` (`schema_version: 2`, `SHA-256: 8eb0a850...`): **phenomenological** 2-mode Kramers hexagon (`924`-state, *not* a microscopic multiorbital `RuCl3`/`Na2IrO3` derivation) on the commuting outward string `wp_axes = yzxyzx` (`k_ring_wp = -3.3569235e-6`, `-2.3612400e-6`). Crucially, the full 6-site winding operator is **not** proportional to $W_p$: `k_ring_wp` carries only `0.0122992%` (`1.229920e-4`) and `0.00193575%` (`1.935750e-5`) of the squared Frobenius norm (`2080` nonzero Pauli strings), so downstream models must never substitute `k_ring_wp * W_p` for the full ring interaction.
- **Consumer No-Use Audit:** Audited `src/`, `test/`, and `scripts/` on 2026-12-06; zero Python modules, scripts, or tests currently read `k_ring_wp` or positional columns from `extended_kitaev_material_couplings.dat`.

## Mandatory Companion Metadata (`<stem>.meta.json`)

Every `.dat` file imported into `kitaev_numerics/` or `kitaev_walk_geometry/` must include a companion `<stem>.meta.json` checked by `scripts/sync_external_data.py --verify`:

```json
{
  "source_repo": "kitaev-numerics",
  "git_sha": "<40-char commit SHA>",
  "sha256": "<sha256 of sibling .dat file>",
  "unit_convention": "pauli_K_minus_1_h111",
  "geometry": "honeycomb_torus_3x3_N18",
  "parameters": {"K": -1.0, "field_axis": [1, 1, 1]}
}
```
