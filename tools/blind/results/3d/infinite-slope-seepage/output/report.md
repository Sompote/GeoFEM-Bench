# Infinite slope with slope-parallel seepage: strength-reduction analysis

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra, φ–c strength reduction), driven through its MCP server.
**Result:** FS = **1.27** (φ–c reduction, ψ = 0, 0.5 m mesh). The classical infinite-slope formula gives 1.393. Most of the gap comes from the non-associated flow rule that the problem specifies (ψ = 0), as explained below.

## 1. Model

| Item | Choice |
|---|---|
| Geometry | A 40 m long strip of slope in plan (x = down-slope), 1 m wide (y). The ground falls at 20° from z = 14.56 m (x = 0) to z = 0 (x = 40). The soil layer is 3.0 m thick measured vertically and parallel to the ground. It is defined by four boreholes (two at each end) with thicknesses [3.0 m soil, 0.6 m bedrock]. |
| Bedrock | Below the soil and down to the flat model base (z = −3.6 m) the material is linear elastic "bedrock" (E = 2·10⁷ kPa, ν = 0.2, k ≈ 0). The soil–rock contact is continuous (no interface), so the base is **rough and rigid**. |
| Boundaries | Base fixed. y-faces are rollers (plane strain). The rock parts of the x-end faces are rollers. The soil end faces (x = 0 and x = 40, 3 m high) are **free**, loaded by equal and opposite total side pressures of 10/30/50 kPa in three 1 m bands. These pressures stop the cut ends from failing locally. They cancel in the global equilibrium of the slab, so they do no work in the translational (infinite-slope) mechanism. Changing them (K≈0.5 to K≈1 values) changed FS by < 1 %. |
| Pore pressures | Prescribed through a phreatic surface parallel to the slope. Tellus3D uses γw = 10 kN/m³ (hard-wired) and hydrostatic pressure below the phreatic level. I therefore placed the phreatic surface 0.401 m below the ground, so that the pore pressure on the slip plane (soil base) equals the exact slope-parallel-flow value: u = γw·H·cos²β = 9.81·3·cos²20° = 25.99 kPa. FE check at x = 20 m: u = 25.99 kPa at the base. Above the base the prescribed u is up to 1.3 kPa lower than the exact flow net (u = 8.66·d). This does not affect the critical (basal) plane. Tellus3D's steady-seepage option needs a free water body, which this problem does not have, so the pressures were prescribed. |
| Soil | Mohr–Coulomb, drained: c' = 10 kPa, φ' = 32°, ψ = 0, γsat = γunsat = 20 kN/m³, E = 20 000 kPa, ν = 0.3. |
| Stages | (0) K0 initial stresses, dry. (1) Plastic gravity equilibrium with the end pressures (dry). (2) Seepage pore pressures switched on (plastic). (3) φ–c reduction (safety phase). Applying gravity in the dry state first and then the water was more robust than applying both at once. It also gives effective stresses that are in equilibrium before the strength reduction starts. |

## 2. Mesh and convergence

All runs use 10-node tetrahedra. Element size is the target size (the 3 m layer has about 4–8 elements through its thickness).

| Element size [m] | Elements | FS (ψ = 0) |
|---|---|---|
| 0.75 | 16 680 | 1.286 |
| 0.60 | 24 996 | 1.272 |
| 0.50 | 33 768 | **1.266** (1.262 in an identical earlier run) |
| 0.40 | 78 822 | 1.227 |

Other checks (all on the same model):

- **End-pressure sensitivity** (0.75 m mesh, single-stage run): K≈0.5 pressures gave 1.296; K≈1 pressures gave 1.283.
- **Dry slope** (0.75 m mesh): FE 2.179. The classical formula gives 2.235 and the Davis ψ = 0 value is 2.146.
- **Associated flow** (ψ = 32°, 0.5 m mesh): FE 1.423, compared with the classical **1.393** (+2 %). This confirms that the geometry, unit weights and pore pressures reproduce the limit-equilibrium problem. When the flow rule is associated, the FE matches the formula.

The FS values for ψ = 0 fall slowly as the mesh is refined, which is typical of non-associated strength reduction. The 0.4 m mesh contains about 5 % poorly shaped (flat) elements in the thin bedrock wedge. I therefore report the 0.5 m result, FS = 1.27, and give 1.23–1.29 as the range of the mesh study.

The failure mechanism is translational sliding of the whole layer along the soil–rock contact (see `fos_incremental_displacement.png`). Displacements increase uniformly up-slope, and there is no local failure at the end faces. The pore-pressure field is shown in `pore_pressure.png`.

## 3. Hand checks and interpretation

The `hand_checks.py` script gives, on the slip plane, τ = γH cosβ sinβ = 19.28 kPa and σ'n = γH cos²β − u = 26.99 kPa.

- **Classical (Duncan, Wright & Brandon) infinite-slope formula:**
  FS = c'/(γH cos²β tanβ) + (γ'/γ)·tanφ'/tanβ = 0.519 + 0.875 = **1.393**.
- **Non-associated value (ψ = 0):** in the infinite slope the slope-parallel strain must stay zero. With ψ = 0, plastic flow is compatible with that constraint only when σ's = σ'n, so the band fails at τ = c' cosφ' + σ'n sinφ' (Davis). Applying strength reduction to that condition gives FS = **1.245**.

The FE result for ψ = 0 (1.23–1.29) lies at this non-associated value, and the run with ψ = φ (1.42) lies at the classical formula. The difference between 1.39 and 1.27 is therefore a real consequence of the zero-dilatancy flow rule specified in the problem, not a modelling error.

If the classical limit-equilibrium definition is wanted, the value is 1.39. The strength-reduction FS with ψ = 0, as requested, is **1.27**.

## 4. Files

| File | Contents |
|---|---|
| `answer.json` | Reported result |
| `infinite_slope_final.tellus3d` | Final model, 0.5 m mesh, ψ = 0 |
| `slope_L40_*.tellus3d` | Earlier variants of the model |
| `hand_checks.py` | Analytical checks |
| `fos_incremental_displacement.png`, `pore_pressure.png` | Result plots |
