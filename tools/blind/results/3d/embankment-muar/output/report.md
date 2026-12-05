# Muar trial embankment built to failure: Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D FE, 10-node tetrahedra, coupled consolidation), driven through its MCP server. Model file: `output/muar.tellus3d`.

## Model
- **Geometry:** quarter model with symmetry planes at x = 0 (the embankment centreline, across the width) and y = 0 (mid-length). Plan extent is 0–80 m × 0–85 m, as given in problem.json. The embankment base is 39 m × 89 m (half: 19.5 × 44.5 m). This leaves about 60 m (≈3 base half-widths and >8 H) beyond the toe in x, and 40 m in y.
- **Soil profile (z = 0 at ground):** weathered crust 0 to −2.0 m; very soft silty clay −2.0 to −8.3 m; soft silty clay −8.3 to −17.8 m; sandy clay −17.8 to −22.5 m. The model base is at −22.5 m.
- **Fill:** 14 lifts, each 0.5 m thick. Every lift is set back 1 m per side from the one below, which gives 1:2 side slopes. Each lift is a separate soil volume that its phase switches on.
- **Boundary conditions:** the sides are fixed in the normal direction and the base is fully fixed. For drainage, the ground surface (and the fill) drain; the sides and base are closed (Tellus3D default; problem.json does not mention a drainage layer at the base). The sides at x = 0 and y = 0 are symmetry planes, so no flow across them is correct.
- **Initial state:** K0 procedure with K0 = K0,nc = 0.6. The phreatic level is at z = −0.8 m and pore pressures are hydrostatic. Preconsolidation comes from POP: 100 kPa in the crust, 10 kPa in the very soft clay and 0 below.
- **Stages:** 28 phases, as in problem.json. Each lift is placed in an undrained plastic phase (excess pore pressures build up), followed by an 8.75-day coupled consolidation phase. Construction runs up to 7.0 m, or until failure.

## Constitutive models and parameters
- **Clays:** Tellus3D `soft_soil`, a modified Cam-clay-type cap with a Mohr–Coulomb failure line (Brinkgreve 1994). λ\*, κ\*, ν_ur = 0.15, K0,nc = 0.6, c′ = 1 kPa, φ′, ψ = 0, unit weights and permeabilities are taken directly from problem.json:

| Layer | γ (kN/m³) | λ\* | κ\* | φ′ (°) | POP (kPa) | k_h / k_v (m/day) |
|---|---|---|---|---|---|---|
| Weathered crust | 16.5 | 0.130 | 0.026 | 29.8 | 100 | 1.30e-4 / 6.91e-5 |
| Very soft silty clay | 15.5 | 0.217 | 0.043 | 29.8 | 10 | 1.30e-4 / 6.91e-5 |
| Soft silty clay | 15.5 | 0.130 | 0.026 | 27.0 | 0 | 9.50e-5 / 5.18e-5 |
| Sandy clay | 16.0 | 0.043 | 0.0087 | 26.3 | 0 | 9.50e-5 / 5.18e-5 |

  The clays are "undrained" materials: their effective-stress parameters are used with a pore-fluid bulk stiffness equivalent to ν_u = 0.495. The creep index μ\* = 0.004 in the file is not used, because the task asks for consolidation and Tellus3D's creep model does not couple with consolidation.
- **Fill:** drained Mohr–Coulomb with E = 5100 kPa, ν = 0.3, c′ = 19 kPa, φ′ = 26°, ψ = 0 and γ = 20.5 kN/m³.

## Mesh and time stepping
- **Mesh:** target element size 2.5 m. The mesher refines automatically to the 0.5 m lift thickness in the fill and under it, giving 126,576 ten-node tetrahedra and 181,275 nodes.
- **Steps:** each undrained lift used 4–13 automatic load steps. Each consolidation phase used 11 automatically sized time steps over 8.75 days.
- **Run time:** the full analysis took 1012 s.
- **Mesh check:** I attempted a coarser comparison run with a 4 m target size (64k elements). That mesh produced 3 % flat elements in the thin lifts, and the run did not finish within the time available (the solver stalled). So the coarse mesh is unsuitable, and no mesh-convergence comparison is available. The 2.5 m mesh has more than 4 quadratic elements over the depth of the critical very soft layer and about one element per lift, so I consider it adequate. Settlements change smoothly from lift to lift, which supports that.
- **Effect of the consolidation step:** the consolidation phases change the centreline settlement by only about 2–5 mm. With c_v ≈ 1e-4 m/day permeability, almost no dissipation happens in 8.75 days, so the time step has negligible effect on the result.

## Results

| Stage | Centreline ground settlement (x=0, y=0, z=0) |
|---|---|
| H = 1.0 m + 8.75 d | 0.036 m |
| H = 2.0 m + 8.75 d | 0.077 m |
| H = 3.0 m + 8.75 d | 0.131 m |
| **H = 4.0 m (as placed)** | **0.234 m** |
| H = 4.0 m + 8.75 d | 0.239 m |
| H = 4.5 m lift | no convergence: soil body collapses at ΣMstage = 0.856 |

- **Failure:** every phase up to and including H = 4.0 m + 8.75 days converged. The H = 4.5 m lift did not: the soil body collapsed when 85.6 % of the lift weight had been applied (43 steps, displacements growing rapidly). Interpolating linearly in fill weight gives a failure height of 4.0 + 0.856 × 0.5 = 4.43 m, **reported as 4.4 m**.
- **Settlement at H = 4.0 m:** the reported value is the centreline ground settlement at the moment the 4.0 m height is reached, **0.234 m**. After the 8.75-day hold it is 0.239 m.
- **Behaviour before failure:** at H = 4 m the ground heaves about 0.07–0.12 m at and beyond the toe (x = 19.5 to 30 m). The rise in centreline settlement per lift roughly doubles between 3.0 and 4.0 m. Both show undrained shear deformation dominating as failure approaches.
- **3D end effect:** settlements are larger near the embankment ends (up to 0.30–0.32 m around y ≈ 29 m), where the lifts step back.

## Discussion
- **Undrained response:** the very low permeabilities mean that during this fast construction the clay behaves almost undrained. Excess pore pressures reach about 92 kPa at H = 4 m, roughly equal to the applied fill load, and dissipate little in each 8.75-day hold.
- **Plausibility of the failure height:** the failure is a bearing-capacity (undrained) failure through the very soft clay. A rough check: with the Cam-clay strength from POP = 10 kPa at about 4 m depth, s_u ≈ 10–15 kPa, and the fill cohesion adds resistance. Then H_f ≈ (5.1–5.5) s_u / γ_fill + fill strength gives about 4 m, consistent with the 4.4 m computed.
- **Plausibility of the settlement:** settlements of a few decimetres at 4 m are mostly immediate undrained shear settlements plus a small consolidation part, which is plausible for this rate of construction.
- **Uncertainties:** the result depends on the assumed closed base, the POP of the crust (which controls the strength near the surface) and the 0.5 m lift resolution of the failure height (±0.1 m from the interpolation).
