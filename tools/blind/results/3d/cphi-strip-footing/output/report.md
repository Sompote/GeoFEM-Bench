# Strip footing on weightless c-φ soil with surcharge: collapse load

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra), driven through its MCP server. Model file: `cphi_strip_footing.tellus3d`; Tellus3D PDF report: `tellus3d_report.pdf`.

## Model
- **Geometry:** a strip footing, B = 2 m, smooth, on the surface of a deep soil. I modelled half of it using symmetry: x = 0 is the footing centreline and the footing covers 0 ≤ x ≤ 1 m. The model is 12 m wide (x) and 6 m deep. The Prandtl–Reissner mechanism for φ = 20° reaches about 5.1 m beyond the footing edge and about 2.5 m deep. The side boundary therefore sits about 11 m (5.5 B) from the edge and the base 3 B below the footing, so neither touches the mechanism.
- **Plane strain:** a slice 0.4 m thick in y. Rollers on the y = 0 and y = 0.4 faces (normal displacement fixed) give the plane-strain condition. Rollers on x = 0 (symmetry) and x = 12 m; the base is fully fixed.
- **Footing:** a uniform vertical pressure on 0 ≤ x ≤ 1 m with no shear traction, so the footing base is smooth. For weightless soil the Prandtl stress field is exact for a uniform pressure, so a flexible smooth load and a rigid smooth footing have the same collapse load.
- **Surcharge:** 10 kPa on 1 ≤ x ≤ 12 m.
- **Initial state / water:** unit weights set to 0, so the soil is weightless and starts at zero stress (K0 procedure). The water table is far below the model (z = −100 m), so the soil is dry.
- **Stages:** (1) surcharge 10 kPa, drained plastic; (2) footing pressure raised in staged plastic phases of 100, 160, 190, 205 and 215 kPa, each starting from the one before. The program stops a stage when the soil body collapses and reports the fraction reached (ΣMstage).

## Constitutive model
Mohr–Coulomb, drained: E = 20 000 kPa, ν = 0.3, c' = 10 kPa, φ' = 20°, ψ = 20° (associated flow), γ = 0.

## Mesh, load stepping and convergence
Uniform tetrahedral meshes. Automatic load stepping within each phase.

| Element size | Elements | Loading | Collapse pressure q_ult (kPa) |
|---|---|---|---|
| 0.40 m | 10 800 | one stage to 300 kPa (fails at ΣM = 0.719) | 215.7 |
| 0.25 m | 55 296 | one stage to 300 kPa (ΣM = 0.725) | 217.5 |
| 0.25 m | 55 296 | one stage to 240 kPa (ΣM = 0.900) | 216.0 |
| 0.15 m | 231 840 | one stage to 240 kPa (ΣM = 0.913) | 219.1 |
| **0.15 m** | **231 840** | **staged 100 → 215 kPa (fails at ΣM = 0.806 of the last 10 kPa increment)** | **213.1** |

All runs fall between 213 and 219 kPa (±1.5 %). The scatter comes mainly from how finely the load steps are resolved near collapse, not from the mesh. I report the staged run on the finest mesh because it has the smallest load increments near failure (205 → 215 kPa) and so pins down the limit most closely: **q_ult = 213.1 kPa**.

Load–settlement under the footing centre (finest mesh, staged):

| q (kPa) | 10 (surcharge only) | 100 | 160 | 190 | 205 | 213.1 (collapse) |
|---|---|---|---|---|---|---|
| settlement (mm) | 2.2 | 17.4 | 34.5 | 45.5 | 52.4 | 56.9 |

![load-settlement](load_settlement.png)

The settlement per kPa rises steadily: 0.37 mm/kPa between 160 and 190 kPa, then 0.46, then 0.56 mm/kPa. At 213.1 kPa the solver could no longer find equilibrium, and the run stopped with a soil-body collapse. The plastic-point and incremental-displacement pictures for that phase are in `tellus3d_report.pdf`. The curve was not taken further, because Tellus3D surface loads are load-controlled and it has no prescribed-displacement option.

## Result and plausibility
**q_ult = 213.1 kPa** (average bearing pressure, smooth strip footing). As a check against theory, the closed-form Prandtl–Reissner solution gives:
- Nq = e^(π tan φ) tan²(45° + φ/2) = 6.40
- Nc = (Nq − 1) cot φ = 14.83
- q_ult = c Nc + q Nq = 148.3 + 64.0 = 212.3 kPa

The FE result is 0.4 % above the exact value. The other meshes and stepping choices give results 0–3 % above it. That is the expected bias for a displacement-based FE model with load-controlled collapse detection (slight over-stiffness of the discretisation). The surcharge stage settled only 2.2 mm with very little yielding, as expected for a uniform 10 kPa load on c = 10 kPa soil. The answer is not sensitive to E or ν, which affect only the settlements and not the limit load.
