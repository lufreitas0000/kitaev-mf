# Historical Unverified Pilot Data & Quarantined Legacy Exports

These `.dat` files are quarantined from active verification:
1. **2026-11-07 pilot runs** (prior to spinning out `kitaev-numerics`): **not** certified external oracle benchmarks (`W001-REVIEW-01` / `FND-ORACLE`) and must never be cited as verified ED or 2-RDM SDP evidence.
2. **`extended_kitaev_material_couplings_v1_superseded_ring.dat`** (`SHA-256: 063db9a3ca3b61d4f1a05dcb234cc735b8293d7fba55f6ee4555ac2c6c74e457`, imported from `kitaev-derivation@b8d2aa7`): quarantined per `kitaev-derivation#8` / `kitaev-mf#39` (`ERRATUM_20261202_k_ring_wp_v2.md`). Its legacy `k_ring_wp` column (`+1.27710765e-5`, `+3.24752400e-5` on `XYZXYZ`, which anticommutes with all six bonds) was superseded by the segregated `v2` exports in `data/external/kitaev_derivation/`. Separate 2nd+4th-order BDL bond couplings in that table match the clean `v2` export; only the `k_ring_wp` column is superseded.
