# Rough rigid strip footing on sand (φ' = 30°): N_γ bearing capacity

**Software:** Tellus3D 4.4.4 (10-node tetrahedra, Mohr–Coulomb, driven through its MCP server). Post-processing was done with Python (`c_series.py`).

## Model
- **Geometry:** strip footing, B = 2 m, on the ground surface, no surcharge. Only half the problem is modelled because it is symmetric: x = 0 is the footing centreline with a roller boundary, and the footing covers 0 ≤ x ≤ 1 m. The soil domain is 14 m wide (13 m = 6.5B beyond the edge) and 7 m deep (3.5B). The Prandtl-type mechanism for φ = 30° stays well inside it: the heave dies out about 3 m from the edge. An earlier 8 × 5 m domain gave a collapse load only 3 % lower.
- **Plane strain:** a 3D slice 0.25 m thick in y, with rollers on both y faces, so u_y = 0 everywhere. The sides have rollers and the base is fixed.
- **Footing:** a linear-elastic block 1 m × 0.5 m, with E = 3×10⁷ kPa, ν = 0.2 and no weight. Its nodes are shared with the soil, so the base is **perfectly rough** and **rigid**. The load is a uniform pressure on top of the block. A stiff plate element was also tried. It gave the same kind of answer but stalled earlier, so it was not used.
- **Initial state:** K0 procedure with γ = 18 kN/m³ and K0 = 0.5, dry (water table well below the model). σ'v at 5 m depth is 90.5 kPa (checked).
- **Soil:** Mohr–Coulomb, φ' = 30°, ψ = 30° (associated flow), E = 30 000 kPa, ν = 0.3.
- **Loading:** one plastic phase, load-controlled up to a target pressure. Tellus3D reports the fraction reached at collapse, ΣMstage, and q_ult = ΣMstage × target.

## Numerical difficulty and how it was handled
With c' at or below 0.5 kPa, the soil next to the rigid footing corner has almost no strength. Tellus3D then stops with "soil body collapses" before a global mechanism has formed. The settlement at that point is only about 1.5–2 times the elastic value. The stopping load also depends on the mesh and the load path:

| c' = 0.5 kPa, rigid block | 0.35 m mesh | 0.25 m mesh | 0.18 m mesh |
|---|---|---|---|
| q at "collapse" (kPa) | 298 | 229–237 (single stage), 201 (staged) | 165–215 |

These numbers do not converge with mesh refinement, so none of them was taken as the answer.

**Verification of the solver and mesh.** A rough rigid footing on Tresca soil (φ = 0, c = 10 kPa, K0 = 1) with the same 0.25 m mesh and single-stage procedure gave q_ult = 50.2 kPa = 5.02c. The exact value is 5.14c, so the error is −2.4 %. With a small cohesion the procedure therefore finds the true collapse load to within a few per cent.

**Cohesion extrapolation.** The analysis was repeated with c' = 2–8 kPa, everything else unchanged (0.25 m mesh, single stage, target load about 1.2 × the expected collapse load). In this range the failure is a clean global mechanism: a rigid wedge under the footing, a radial fan and a passive zone, with the surface heaving out to about 3 m from the edge (`mechanism_c3.png`). For c' = 3 kPa, two different target loads gave 337.6 and 343.2 kPa, so the path scatter is ±1 %. With c' = 8 kPa the scatter is about ±5 %. Because q_ult is almost linear in c' (q_ult = q_γ + c'·N_c), a straight line was fitted and extended back to c' = 0:

| c' (kPa) | 2 | 3 | 3 | 4 | 5 | 6 | 8 | 8 |
|---|---|---|---|---|---|---|---|---|
| q_ult (kPa) | 326.4 | 343.2 | 337.6 | 391.8 | 399.6 | 430.6 | 517.6 | 474.4 |

| fit range | slope (= N_c) | intercept q_ult(c'→0) |
|---|---|---|
| c' = 2–8 | 29.2 | 260.3 kPa |
| c' = 3–8 | 30.1 | 254.3 kPa |
| c' = 3–6 | 29.3 | 257.4 kPa |

The fitted slopes, 29–30, match the Prandtl–Reissner N_c = 30.1 for φ = 30°. This is an independent check that the c' > 0 runs give real collapse loads. Plot: `c_series.png`.

## Result
**q_ult = 257 kPa**, the mean of the three extrapolations, with a fit spread of ±3 kPa. This gives N_γ = q_ult / (½γB) = 257 / 18 = **14.3**. The same line gives about 272 kPa at the allowed c' = 0.5 kPa. That value was not computed directly, because direct c' = 0.5 kPa runs stall early as shown above.

## Discussion of plausibility
- An N_γ of about 14.3 for a rough base and φ = 30° sits in the usual range of rigorous plasticity solutions for rough footings (roughly 14–16). A smooth base would give about half this value.
- The failure mode is as expected. The footing settles about 4 cm at collapse with the c' = 3 kPa run. The neighbouring surface heaves 2–2.5 times as much, which matches the volume expansion of an associated material along a log-spiral fan.
- **Uncertainties:**
  - The result depends on extrapolating in c'. The procedure is verified for N_c (−2.4 %) and its slope matches theory.
  - With a finer 0.18 m mesh, even the c' = 3 kPa run stalled early (278 kPa). Mesh convergence could therefore only be shown indirectly, through the Tresca check (0.25 m rigid rough footing, single stage: −2.4 %; 0.18 m flexible load, staged in small increments: 51.7 kPa, +0.6 %).
  - The overall uncertainty is judged to be about ±7 %.

Files: `ngamma_rough_c3.tellus3d` (model as saved, c' = 3 kPa run), `c_series.py`, `c_series.png`, `mechanism_c3.png`.
