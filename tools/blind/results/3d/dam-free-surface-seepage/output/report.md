# Unconfined seepage through a rectangular dam: Tellus3D analysis

**Software:** Tellus3D 0.1.0 (3D geotechnical FE code, 10-node tetrahedra, steady-seepage module), driven through its MCP server. Pre- and post-processing were done with Python scripts (`scripts/analyse.py`, `scripts/plot.py`, `scripts/mcp.py`).

## Model
- **Geometry:** a drawn soil cluster 10 m long (x = 0 to 10, flow direction), 10 m high (z = 0 to 10) and 1 m thick (y = 0 to 1, the unit length). Tellus3D works only in 3D, so plane flow is modelled as a 1 m slice. The y = 0 and y = 1 faces are no-flow, so the flow is 2D.
- **Boundary conditions:** the Tellus3D water bodies ("pools") set the heads. The upstream reservoir covers x = -1 to 0 with its level at 8 m, giving h = 8 m on the upstream face below z = 8. The tailwater covers x = 10 to 11 with its level at 2 m, giving h = 2 m on the downstream face below z = 2. The program treats soil faces above a water level as seepage faces (p ≤ 0, outflow only); the results confirm this, since the downstream face has h = z where water exits. The base z = 0 and the side faces are closed (impermeable). The crest is exposed but takes no inflow.
- **Analysis:** a steady saturated/unsaturated seepage phase (the phase's `seepage` water option), with the same pools in the initial phase. The mechanical part plays no role here: the soil is linear elastic and has no effect on the flow.
- **Material:** homogeneous and isotropic, k = 1e-6 m/s (entered as 0.0864 m/day, the program's unit). The program reduces permeability above the phreatic surface internally; the user cannot set this.

## Mesh and convergence
I used structured tetrahedral meshes with element sizes of 1.0, 0.5 and 0.25 m (600 / 4 920 / 41 280 quadratic tetrahedra). The seepage solve took about 1 s on the 0.5 m mesh.

**Discharge evaluation.** Tellus3D gives no flux directly. I read the nodal groundwater heads on a regular grid in the y = 0 plane (spacing h/2, which falls exactly on mesh nodes) and took ∂h/∂x by central differences. I then integrated q(x) = -k ∫ ∂h/∂x dz over the saturated part of each vertical section (h ≥ z, trapezoidal rule), for every section x = 0 to 10 m.

I used only the saturated zone because applying k_sat to the whole height does not conserve mass: q varies from 3.1e-6 to 4.5e-6 between sections. That shows the solver uses a much lower permeability above the phreatic line. The saturated-zone flux is constant along the dam to within about ±1.5 %, as continuity requires, so the flow above the phreatic line is negligible.

| element size | elements | mean q (1.5 ≤ x ≤ 8.5) [m³/s/m] | min-max over sections |
|---|---|---|---|
| 1.0 m | 600 | 3.019e-6 | 2.92e-6 to 3.13e-6 |
| 0.5 m | 4 920 | 3.007e-6 | 2.95e-6 to 3.06e-6 |
| 0.25 m | 41 280 | **3.002e-6** | 2.95e-6 to 3.03e-6 |

The mean changes by 0.4 % and then 0.15 % as the mesh is refined, and the scatter between sections halves with each refinement. The result is converged to well under 1 %.

## Results
**Discharge per metre length: q = 3.00 × 10⁻⁶ m³/s/m** (finest mesh).

- `discharge_phreatic.png` shows the discharge per section and the computed phreatic surface. The phreatic surface falls from 8 m at the upstream face to a seepage-face exit point at about 3.0 m on the downstream face (2.75 to 3.0 m depending on the mesh). That is about 1 m above the tailwater. Everywhere it lies above the Dupuit parabola, as it should.
- `head_field.png` shows the groundwater head field (0.5 m mesh).
- `dam.tellus3d` is the model file and `results.json` holds the section data.

## Plausibility
Charny proved that the Dupuit formula gives the exact discharge for a rectangular dam even though the Dupuit free surface is not exact: q = k (H1² - H2²) / (2L) = 1e-6 × (64 - 4) / 20 = 3.0e-6 m³/s/m. The FE result agrees with this within 0.1 %. The FE free surface is higher than the Dupuit parabola and there is a seepage face above the tailwater. Both match classical free-surface solutions (Polubarinova-Kochina, Harr). The closed-form value was used only as a check, not to tune the model. The only remaining approximations are the program's internal unsaturated permeability and the finite-difference post-processing. Both are small, as the flux varying by only ±1.5 % between sections shows.
